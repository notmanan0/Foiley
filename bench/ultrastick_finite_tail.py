"""Run independent AVL and flow5 fin-removal controls at the matched 25e trim."""
import argparse
import json
import re
import shutil
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from ultrastick_components import metrics


def run(matched, avl, flow5, work, refinement):
    alpha = json.loads((matched / "results.json").read_text())["alpha"]
    mass = np.eye(4)
    mass[1, 2], mass[2, 1] = -0.014 / 0.089, -0.014 / 0.162
    pieces = (matched / "case.avl").read_text().split("\nSURFACE\n")
    assert len(pieces) == 4
    results = {}
    for case, keep in [("fin", (2,)), ("tail_pair", (1, 2))]:
        d = work / case
        d.mkdir(exist_ok=False, parents=True)
        for name in ["case.mass", "flow5-polar.xml", "script.xml", "NACA 0014.dat", "NACA 0005.dat"]:
            shutil.copyfile(matched / name, d / name)
        lines = (pieces[0] + "".join("\nSURFACE\n" + pieces[i+1] for i in keep)).splitlines()
        for i, line in enumerate(lines[:-1]):
            if line.startswith("#Nchord") or line.startswith("#Xle Yle Zle"):
                column = 0 if line.startswith("#Nchord") else 5
                fields = lines[i+1].split()
                fields[column] = str(max(1, round(int(fields[column]) * refinement)))
                lines[i+1] = " ".join(fields)
        (d / "case.avl").write_text("\n".join(lines)+"\n")
        command = ["load case.avl", "mass case.mass", "mset", "0", "oper", f"a a {alpha}",
                   "m", "v 19", f"e {alpha}", "", "x", "sb", "body.sb", "", "quit"]
        subprocess.run([avl], cwd=d, input="\n".join(command)+"\n", text=True, check=True,
                       stdout=subprocess.DEVNULL, timeout=60)
        sb = (d / "body.sb").read_text()
        scale = 0.5 * 1.225 * 19 * 0.31 * 1.27 / 0.162
        def coeff(name):
            return float(re.search(rf"\b{name}\s*=\s*([-+\d.Ee]+)", sb)[1])
        force_scale = scale * 0.162 / (1.27 * 1.959)
        avl_row = dict(Nv=scale*coeff("Cnv"), Nr=scale*1.27/2*coeff("Cnr"),
                       Yv=force_scale*coeff("CYv"), Yr=force_scale*1.27/2*coeff("CYr"))
        tree = ET.parse(matched / "flow5-plane.xml")
        plane = tree.find("Plane")
        for i, wing in enumerate(plane.findall("wing")):
            if i not in keep:
                plane.remove(wing)
        # The script runner requires a surface in the main-wing slot. Only
        # change the role label. Preserve nodes, rotation and side count.
        plane.findall("wing")[0].find("Type").text = "MAINWING"
        for element in plane.iter():
            if element.tag in ("x_number_of_panels", "y_number_of_panels"):
                element.text = str(max(1, round(int(element.text) * refinement)))
        tree.write(d / "flow5-plane.xml", encoding="utf-8", xml_declaration=True)
        subprocess.run([flow5, "-s", d.resolve() / "script.xml"], cwd=d, check=True, timeout=90)
        log, = d.glob("script_*/*.log")
        rows = log.read_text(encoding="utf-8").split("Lateral state matrix")[1].strip().splitlines()[:4]
        matrix = np.array([row.split() for row in rows], dtype=float)
        angle = np.deg2rad(alpha)
        flow_row = metrics(matrix, angle, mass)
        # Recover the force derivative before the -U yaw-rate kinematic term.
        flow_row["Yr"] = np.sin(angle)*matrix[0, 1] + np.cos(angle)*(matrix[0, 2]+19)
        results[case] = dict(AVL=avl_row, flow5={k: flow_row[k] for k in ("Nv", "Nr", "Yv", "Yr")})
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("matched", "avl", "flow5", "work"):
        parser.add_argument("--"+key, required=True, type=Path)
    parser.add_argument("--refinement", type=float, default=1)
    args = parser.parse_args()
    run(args.matched, args.avl.resolve(), args.flow5.resolve(), args.work, args.refinement)
