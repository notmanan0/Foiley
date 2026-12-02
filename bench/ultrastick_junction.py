"""Refine the Ultra Stick isolated fin, tail pair and complete lifting surfaces."""
import argparse
import copy
import json
import subprocess
from pathlib import Path

import numpy as np
from ultrastick_components import metrics


def run(project_path, executable, work):
    original = json.loads(project_path.read_text())
    definition = original["plane_polars"].pop()["def"]
    inertia = definition["inertia"]
    mass = np.eye(4)
    mass[1, 2] = -inertia["ixz"] / inertia["ixx"]
    mass[2, 1] = -inertia["ixz"] / inertia["izz"]
    results = []
    for component in ("fin", "tail_pair", "aircraft"):
        for scale, gap in [(0.75, 0), (1, 0), (1.5, 0), (2, 0), (1, 1), (1, 5)]:
            project = copy.deepcopy(original)
            plane = project["planes"][0]
            if component == "fin":
                plane["wings"] = [w for w in plane["wings"] if w["kind"] == "Fin"]
            if component == "tail_pair":
                plane["wings"] = [w for w in plane["wings"] if w["kind"] in ("Fin", "Elevator")]
            for wing in plane["wings"]:
                if wing["kind"] == "Fin":
                    wing["position"]["z"] += gap / 1000
                for section in wing["sections"]:
                    for key in ("nx", "ny"):
                        section[key] = max(1, round(scale * section[key]))
            for method in ("Vlm1", "Vlm2"):
                directory = work / f"{component}-{scale}-{gap}-{method}"
                directory.mkdir(exist_ok=True, parents=True)
                (directory / "input.foiley").write_text(json.dumps(project))
                polar_def = dict(definition, method=method, include_fuse=False)
                study = {"save": "run.foiley", "steps": [{"import": "input.foiley"}, {"plane_polar": {"def": polar_def}}]}
                (directory / "study.json").write_text(json.dumps(study))
                subprocess.run([executable, "-q", "run", "study.json"], cwd=directory, check=True, stdout=subprocess.DEVNULL)
                polar = json.loads((directory / "run.foiley").read_text())["plane_polars"][-1]
                matrix = np.array(polar["points"][0]["stability"]["a_lat"])
                values = metrics(matrix, np.deg2rad(definition["range"]["from"]), mass)
                results.append(dict(component=component, refinement=scale, gap_mm=gap, method=method, **values))
    (work / "junction.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", required=True, type=Path)
    parser.add_argument("--foiley", required=True, type=Path)
    parser.add_argument("--work", required=True, type=Path)
    args = parser.parse_args()
    run(args.project, args.foiley.resolve(), args.work)
