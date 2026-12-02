"""Fixed-trim AVL treatment experiments on the matched, winged Ultra Stick project."""
import argparse
import copy
import itertools
import json
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from ultrastick_matrix_swaps import modal_properties
from ultrastick_replay import body_axes, replay


FACTORS = ("core", "stations", "incidence", "loads")
ALL = "+".join(FACTORS)


def treatments():
    yield "current"
    for n in range(1, len(FACTORS) + 1):
        for combination in itertools.combinations(FACTORS, n):
            yield "+".join(combination)
    # Separate changes to moment recovery from changes to total side force.
    yield "moments"
    yield "core+moments"


def derivatives(executable, project, selection, gap, treatment):
    command = [executable, project, "avl-trial", str(gap), selection, treatment]
    result = subprocess.run(command, check=True, stdout=subprocess.PIPE, text=True)
    return np.array(json.loads(result.stdout)["derivatives"])


def aircraft_matrix(derivs, polar):
    state = polar["points"][0]["stability"]
    alpha = np.deg2rad(state["alpha"])
    inert = polar["def"]["inertia"]
    mass = np.eye(4)
    mass[1, 2] = -inert["ixz"] / inert["ixx"]
    mass[2, 1] = -inert["ixz"] / inert["izz"]
    prime = np.zeros((4, 4))
    prime[:3, :3] = derivs
    prime[0, 1] += state["u0"] * np.sin(alpha)
    prime[0, 2] -= state["u0"] * np.cos(alpha)
    prime[0, 3] = 9.80665 * np.cos(alpha)
    prime[3] = [0, 1, np.tan(alpha), 0]
    return np.linalg.solve(mass, prime)


def run(args):
    project = json.loads(args.project.read_text())
    polar = project["plane_polars"][-1]
    state = polar["points"][0]["stability"]
    report = dict(aircraft={}, controls=[], replay={})
    models = {}

    # Check the reconstructed A, including gravity, rotation and Ixz, against
    # all 16 entries of the original native project before scoring any variants.
    output = subprocess.check_output(
        [args.executable, args.project, "junction-trial", "0", "aircraft"], text=True)
    historical = [json.loads(line) for line in output.splitlines()]
    original, = [row for row in historical if row["mask"] == 0]
    original_a = aircraft_matrix(original["derivatives"], polar)
    np.testing.assert_allclose(original_a, body_axes(state["a_lat"], state["alpha"]), atol=1e-8)
    models["original"] = original_a
    _, zeta, period = modal_properties(original_a)
    report["aircraft"]["original"] = dict(derivatives=original["derivatives"], a_lat=original_a.tolist(),
                                          damping=zeta, period=period)
    for name in treatments():
        d = derivatives(args.executable, args.project, "aircraft", 0, name)
        matrix = aircraft_matrix(d, polar)
        models[name] = matrix
        _, zeta, period = modal_properties(matrix)
        report["aircraft"][name] = dict(derivatives=d.tolist(), a_lat=matrix.tolist(),
                                        damping=zeta, period=period)
    current, = [row for row in historical if row["part"] == "both" and row["mask"] == 7]
    np.testing.assert_allclose(report["aircraft"]["current"]["derivatives"],
                               current["derivatives"], atol=1e-9)

    control_set = ("current", "core", "stations", "incidence", "loads", "moments",
                   "core+loads", "core+moments", ALL)
    with tempfile.TemporaryDirectory() as temp:
        for scale in (1, 1.5, 2):
            geometry = copy.deepcopy(project)
            for wing in geometry["planes"][0]["wings"]:
                for section in wing["sections"]:
                    for key in ("nx", "ny"):
                        section[key] = max(1, round(section[key] * scale))
            model = Path(temp) / "case.foiley"
            model.write_text(json.dumps(geometry))
            for selection in ("fin", "wing", "tail_pair"):
                if selection != "tail_pair" and scale != 1:
                    continue
                offsets = (-1, 0, 1) if selection == "tail_pair" else (0,)
                for gap in offsets:
                    names = treatments() if (scale, gap, selection) == (1, 0, "tail_pair") else control_set
                    for name in names:
                        d = derivatives(args.executable, model, selection, gap, name)
                        report["controls"].append(dict(surface=selection, scale=scale, gap_mm=gap,
                                                       treatment=name, derivatives=d.tolist()))

    for surface in ("wing", "fin"):
        native = subprocess.check_output(
            [args.executable, args.project, "junction-trial", "0", surface], text=True)
        pre_junction, = [r for r in map(json.loads, native.splitlines()) if r["mask"] == 0]
        for row in report["controls"]:
            if row["surface"] == surface and row["treatment"] in ("core", "current"):
                np.testing.assert_allclose(row["derivatives"], pre_junction["derivatives"], rtol=0, atol=1e-12)

    # Every matrix uses the same measured initial state and published rudder B.
    windows = replay(args.log, [], body_matrices=models)
    for name in models:
        per_window = np.array([w["rmse_p_r_rad_s"][name] for w in windows])
        report["replay"][name] = dict(per_window=per_window.tolist(),
                                      pooled=np.sqrt(np.mean(per_window**2, axis=0)).tolist())
    report["window_start_s"] = [w["start_s"] for w in windows]
    args.output.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("project", "executable", "log", "output"):
        parser.add_argument("--" + arg, required=True, type=Path)
    run(parser.parse_args())
