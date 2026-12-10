"""Compare the flapped aircraft fixture with MIT AVL 3.52. See README, Stability."""
import argparse
import json
import math
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


PROJECT = Path(__file__).resolve().parents[1] / "tests/data/projects/flapped.foiley"
STATES = ("u", "w", "q", "theta", "v", "p", "r", "phi")


def foiley_case(binary, directory, options):
    output = directory / "point.json"
    subprocess.run([binary, "plane", "analyze", PROJECT, "--method", "vlm1",
                    "--inviscid", "--range=0:0:1", *options, "-f", "json", "-o", output],
                   check=True)
    return json.loads(output.read_text())["points"][0]["stability"]


def avl_case(binary, directory, point, name):
    commands = [
        "LOAD case.avl", "MASS case.mass", "MSET", "0", "OPER",
        f"A A {point['alpha']}", "M", f"V {point['u0']}", f"E {point['alpha']}", "", "X",
        "ST", f"{name}.st", "", "MODE", "S", f"{name}.sys", "", "QUIT",
    ]
    subprocess.run([binary], cwd=directory, input="\n".join(commands) + "\n",
                   text=True, stdout=subprocess.DEVNULL, check=True, timeout=60)
    report = (directory / f"{name}.st").read_text()
    lines = (directory / f"{name}.sys").read_text().strip().splitlines()
    if lines[0].split("|")[1].split() != ["elevator"]:
        raise ValueError("Expected one symmetric elevator control")
    rows = [list(map(float, line.split())) for line in lines[1:]]
    if len(rows) != 12 or any(len(row) != 13 for row in rows):
        raise ValueError("Expected the AVL 12-state matrix and one input column")
    return report, rows


def compare(foiley, avl, directory):
    geometry = directory / "case.avl"
    subprocess.run([foiley, "plane", "export", PROJECT, "--avl", geometry,
                    "--mass", directory / "case.mass"], check=True)
    # AVL 3.52 stores only 16 characters of a control name. With this longer
    # name its reader creates separate controls at the root and tip.
    geometry.write_text(geometry.read_text().replace("Elevator_elevator1 ", "elevator "))
    trim = foiley_case(foiley, directory, ["--type", "t7", "--gain", "1,0,1",
                                          "--gain", "1,1,1"])
    report, rows = avl_case(avl, directory, trim, "trim")
    print(f"Foiley trim: alpha={trim['alpha']:.6f} deg, V={trim['u0']:.6f} m/s")
    print("quantity,Foiley,AVL,Foiley_minus_AVL")

    def emit(label, value, reference):
        print(f"{label},{value:.7g},{reference:.7g},{value-reference:.7g}")

    for key in ("Clp", "Cmq", "Cnr", "Clr", "Cnp", "CYp", "CYr", "Cma", "Clb", "Cnb"):
        reference = float(re.search(rf"\b{key}\s*=\s*([-+\d.Ee]+)", report)[1])
        emit(key, trim["nondim"][key.lower()], reference)
    # AVL MODE/S gives body-axis accelerations per degree. Rotate the x/z
    # force and moment pairs into Foiley's trim stability axes.
    elevator = [row[-1] for row in rows[:8]]
    if elevator[2] == 0:
        raise ValueError("AVL produced no elevator pitching moment")
    alpha = math.radians(trim["alpha"])
    for i, j in ((0, 1), (5, 6)):
        x, z = elevator[i], elevator[j]
        elevator[i] = math.cos(alpha) * x + math.sin(alpha) * z
        elevator[j] = -math.sin(alpha) * x + math.cos(alpha) * z
    for state, value, reference in zip(STATES, trim["b"], elevator):
        emit(f"B[{state}/elevator_deg]", value, reference)

    # At zero alpha and beta the body and stability axes coincide. This
    # fixed operating point compares Jacobians without assuming equilibrium.
    zero = foiley_case(foiley, directory, ["--type", "t1", "--speed", "10", "--derivatives"])
    _, rows = avl_case(avl, directory, zero, "zero")
    for state, row, avl_row in zip(STATES, zero["a"], rows):
        for column, value, reference in zip(STATES, row, avl_row):
            emit(f"A[{state}/{column}]", value, reference)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--foiley", type=Path, required=True)
    parser.add_argument("--avl", type=Path, required=True)
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        compare(args.foiley.resolve(), args.avl.resolve(), Path(temp))
