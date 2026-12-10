"""Companion controls for the v1.3.0 performance review (Windows release build).

Run from the repository root. All work files go in a private temporary directory.
profile emits the phase counters from the median wall-time repetition per case.
control pairs identical operating scripts with and without polar accumulation.
"""
import argparse
import json
import os
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import time

import run_bench as bench


def quartiles(samples):
    q = statistics.quantiles(samples, n=4, method="inclusive")
    return statistics.median(samples), q[2] - q[0]


def execute(binary, args, inp, cwd, env, capture=False):
    start = time.perf_counter_ns()
    p = subprocess.run([binary, *args], cwd=cwd, input=inp.encode(), env=env,
                       stdout=subprocess.PIPE if capture else subprocess.DEVNULL,
                       stderr=subprocess.PIPE, timeout=300, check=True)
    return (time.perf_counter_ns() - start) / 1e6, p.stdout


def phase_profile(binary, workload, reps, env, cwd, paired=False):
    cases = bench.CASES if workload == "script" else [workload]
    for case in cases:
        variants = ["base", "reuse"] if paired else ["selected"]
        samples = {v: [] for v in variants}
        for index in range(reps * len(variants)):
            rep, slot = divmod(index, len(variants))
            variant = (variants if rep % 2 == 0 else variants[::-1])[slot]
            run_env = dict(env)
            if paired:
                run_env.pop("FOILEY_REVIEW_WAKES", None)
                if variant == "reuse":
                    run_env["FOILEY_REVIEW_WAKES"] = "1"
            polar = cwd / "result.pol"
            polar.unlink(missing_ok=True)
            inp = bench.script(*bench.CASES[case], polar.name, cwd) if workload == "script" else ""
            _, out = execute(binary, [workload], inp, cwd, run_env, capture=True)
            lines = out.decode(errors="replace").splitlines()
            mark = next(i for i, line in enumerate(lines) if "wall_ns " in line)
            wall = int(lines[mark].rsplit("wall_ns ", 1)[1]) / 1e6
            phases = {}
            for line in lines[mark + 1:]:
                key, count, work, path = line.split()
                phases[key] = (int(count), int(work) / 1e6, int(path) / 1e6)
            rows = lines[mark - 1] if workload != "script" else len(bench.read_polar(polar))
            samples[variant].append(dict(wall=wall, phases=phases, rows=rows))
        for variant, data in samples.items():
            median = sorted(data, key=lambda sample: sample["wall"])[(reps - 1) // 2]
            print(json.dumps(dict(case=case, variant=variant, **median, iqr=quartiles([s["wall"] for s in data])[1],
                                  all_wall=[s["wall"] for s in data])), flush=True)


def control(binary, reps, env, cwd):
    null = [execute(binary, [], "QUIT\n", cwd, env)[0] for _ in range(max(reps, 21))]
    print("QUIT median/IQR ms", *quartiles(null), flush=True)
    for case, (geom, oper) in bench.CASES.items():
        setup = "PLOP\nG F\n\n" + bench.geom(geom, cwd) + "QUIT\n"
        setup_ms = [execute(binary, [], setup, cwd, env)[0] for _ in range(reps)]
        times = {True: [], False: []}
        for i in range(reps):
            for pacc in ((True, False) if i % 2 == 0 else (False, True)):
                polar = cwd / "result.pol"
                polar.unlink(missing_ok=True)
                op = oper if pacc else oper.replace("PACC\n@POL\n\n", "")
                inp = bench.script(geom, op, polar.name, cwd)
                times[pacc].append(execute(binary, [], inp, cwd, env)[0])
                if pacc and not bench.read_polar(polar):
                    raise RuntimeError(f"{case} produced no polar")
        delta = [on - off for on, off in zip(times[True], times[False])]
        print(case, "setup", *quartiles(setup_ms), "PACC-on", *quartiles(times[True]),
              "PACC-off", *quartiles(times[False]), "paired-difference", *quartiles(delta), flush=True)


def identity(binary, cwd):
    release = bench.EXES["foiley"][0]
    path = cwd / "result.pol"
    for jobs in (1, 8):
        env = dict(os.environ, FOILEY_JOBS=str(jobs))
        for name, (geom, oper) in bench.CASES.items():
            inp = bench.script(geom, oper, path.name, cwd)
            outputs = []
            for program in (release, binary):
                path.unlink(missing_ok=True)
                execute(program, [], inp, cwd, env)
                outputs.append(path.read_bytes())
            assert outputs[0] == outputs[1], (name, jobs)
        print("byte-identical corpus polars", len(bench.CASES), "jobs", jobs, flush=True)
    fixtures = Path(bench.ROOT) / "tests/data/xfoil699"
    for script in sorted(fixtures.glob("*.in")):
        path.unlink(missing_ok=True)
        execute(binary, [], script.read_text().replace("@POL", path.name), cwd, dict(os.environ))
        expected = bench.read_polar(script.with_suffix(".pol"))
        actual = bench.read_polar(path)
        assert len(expected) == len(actual) == 5 and expected == actual, script.stem
    print("six MIT 6.99 files matched in all printed numerical columns", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["profile", "control", "corpus", "identity"])
    parser.add_argument("workload", nargs="?", choices=["short", "mesh", "script"], default="script")
    parser.add_argument("--exe", type=Path)
    parser.add_argument("--dp", type=Path)
    parser.add_argument("--reps", type=int, default=5)
    parser.add_argument("--paired-wakes", action="store_true")
    args = parser.parse_args()
    default = "target/release/examples/cost_profile.exe" if args.action == "profile" else bench.EXES["foiley"][0]
    binary = (args.exe or Path(default)).resolve()
    if args.reps < 2:
        parser.error("IQR needs at least two repetitions")
    with tempfile.TemporaryDirectory() as tmp:
        if args.action == "corpus":
            bench.EXES["foiley"] = [str(binary)]
            if args.dp:
                bench.EXES["xfoil-dp"] = [str(args.dp.resolve())]
            bench.OUT = tmp
            sys.exit(bench.main(["--reps", str(args.reps)]))
        elif args.action == "identity":
            identity(binary, Path(tmp))
        elif args.action == "profile":
            phase_profile(binary, args.workload, args.reps, dict(os.environ), Path(tmp), args.paired_wakes)
        else:
            control(binary, args.reps, dict(os.environ), Path(tmp))
