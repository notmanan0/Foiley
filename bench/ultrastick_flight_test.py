"""Compare three native solvers with the flight-identified UMN Ultra Stick 25e.

Supply the lab's UltraStick25e.xml and UltraStick25e.mass (see the report).
The work directory receives intermediate inputs, native outputs and results.
"""
import argparse
import json
import math
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TEMPLATES = ROOT / "docs/flight-dynamics"
MASS, SPEED, RHO = 1.959, 19.0, 1.225
AREA, SPAN, CHORD = 0.31, 1.27, 0.25
IXX, IYY, IZZ, IXZ = 0.089, 0.144, 0.162, 0.014


def mode(matrix):
    lateral = np.asarray(matrix, dtype=float)
    pole, = [v for v in np.linalg.eigvals(lateral) if v.imag > 1e-6]
    return dict(real=pole.real, imag=pole.imag, damping=-pole.real / abs(pole),
                period=2 * math.pi / pole.imag)


def write_xml(tree, path):
    ET.indent(tree)
    tree.write(path, encoding="utf-8", xml_declaration=True)


def compare(args):
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    geometry = ET.parse(args.geometry)
    plane = geometry.find("Plane")
    plane.remove(plane.find("body"))
    plane.find("has_body").text = "false"
    for tag in ("Left_Side_FoilName", "Right_Side_FoilName"):
        for foil in plane.iter(tag):
            foil.text = "NACA 0014" if "0014" in foil.text else "NACA 0005"
    tail = next(w for w in plane.findall("wing") if w.findtext("Type") == "ELEVATOR")
    rows = [list(map(float, line.split("!")[0].split()[:4]))
            for line in args.mass.read_text().splitlines()
            if "!" in line and not line.lstrip().startswith("#")]
    rows = np.array(rows)
    cg = np.average(rows[:, 1:], axis=0, weights=rows[:, 0]) * 0.0254
    inertia = dict(mass=MASS, cog=dict(zip("xyz", cg)), ixx=IXX, iyy=IYY,
                   izz=IZZ, ixz=IXZ, ixy=0.0, iyz=0.0)
    reference = dict(Custom=dict(area=AREA, span=SPAN, chord=CHORD))
    definition = dict(kind="FixedSpeed", method="Vlm1", reference=reference,
                      inertia=inertia, velocity=SPEED, viscous=False)
    foiley = args.foiley.resolve()

    def run_point(alpha, incidence, derivatives=False):
        tail.find("Tilt_angle").text = str(incidence)
        write_xml(geometry, work / "plane.xml")
        definition.update(derivatives=derivatives,
                          range={"from": alpha, "to": alpha, "step": 1})
        study = {"save": "run.foiley", "steps": [
            {"import": "plane.xml"}, {"plane_polar": {"def": definition}}]}
        (work / "study.json").write_text(json.dumps(study))
        subprocess.run([foiley, "-q", "run", "study.json"], cwd=work, check=True,
                       stdout=subprocess.DEVNULL)
        project = json.loads((work / "run.foiley").read_text())
        return project["plane_polars"][0]["points"][0], project

    target_cl = MASS * 9.80665 / (0.5 * RHO * SPEED**2 * AREA)
    def residual(angles):
        point, _ = run_point(*angles)
        return np.array([point["cl"] - target_cl, point["cm"]])

    # Solve only lift=weight and pitching moment=0. No modal data enters trim.
    angles = np.array([3.0, 0.0])
    for _ in range(5):
        error = residual(angles)
        if np.max(abs(error)) < 1e-5:
            break
        jacobian = np.column_stack([(residual(angles + step) - error) / 0.1
                                    for step in np.eye(2) * 0.1])
        angles -= np.linalg.solve(jacobian, error)
    else:
        raise ValueError("Lift and pitch trim failed")
    alpha, incidence = angles
    point, project = run_point(alpha, incidence, True)
    results = {"alpha": alpha, "equivalent_tail_incidence": incidence, "cg": cg.tolist(),
               "Foiley": mode(point["stability"]["a_lat"])}
    subprocess.run([foiley, "plane", "export", "run.foiley", "--avl", "case.avl",
                    "--xml", "metric.xml"], cwd=work, check=True)
    # The exporter uses geometric reference dimensions. Use the flight-paper
    # values consistently across the three solvers.
    avl_geometry = work / "case.avl"
    lines = avl_geometry.read_text().splitlines()
    lines[lines.index("#Sref Cref Bref") + 1] = f"{AREA} {CHORD} {SPAN}"
    avl_geometry.write_text("\n".join(lines) + "\n")
    (work / "case.mass").write_text(
        "Lunit = 1 m\nMunit = 1 kg\nTunit = 1 s\ng = 9.80665\nrho = 1.225\n"
        + " ".join(map(str, [MASS, *cg, IXX, IYY, IZZ, 0, IXZ, 0])) + "\n")
    commands = ["load case.avl", "mass case.mass", "mset", "0", "oper",
                f"a a {alpha}", "m", f"v {SPEED}", f"e {alpha}", "", "x", "st",
                "case.st", "", "mode", "s", "case.sys", "", "quit"]
    subprocess.run([args.avl.resolve()], cwd=work, check=True, input="\n".join(commands)+"\n",
                   text=True, timeout=120, stdout=subprocess.DEVNULL)
    results["AVL"] = mode(np.loadtxt(work / "case.sys", skiprows=2)[4:8, 4:8])

    geo = ET.parse(work / "metric.xml")
    geo.getroot().tag = "xflplane"
    for wing, model in zip(geo.findall("Plane/wing"), project["planes"][0]["wings"], strict=True):
        rx = model["rx"] if model["two_sided"] else -model["rx"]
        for tag, value in [("Rx_angle", rx), ("Ry_angle", model["ry"]),
                           ("Two_Sided", model["two_sided"]), ("symmetric", model["symmetric"])]:
            ET.SubElement(wing, tag).text = str(value).lower()
    write_xml(geo, work / "flow5-plane.xml")
    polar = ET.parse(TEMPLATES / "flow5-polar.xml")
    for tag, value in dict(Plane_Name=plane.findtext("Name"), Reference_Area=AREA,
                           Reference_Span_Length=SPAN, Reference_Chord_Length=CHORD,
                           Fixed_Velocity=SPEED, Mass=MASS, CoG=",".join(map(str, cg)),
                           CoG_Ixx=IXX, CoG_Iyy=IYY, CoG_Izz=IZZ, CoG_Ixz=IXZ).items():
        polar.find(".//"+tag).text = str(value)
    write_xml(polar, work / "flow5-polar.xml")
    script = ET.parse(TEMPLATES / "flow5-script.xml")
    foils = script.find(".//Foil_Dat_Files")
    foils.clear()
    for foil in project["foils"]:
        name = foil["name"]
        filename = name + ".dat"
        (work / filename).write_text(name + "\n" + "\n".join(
            f"{x} {y}" for x, y in zip(foil["x"], foil["y"])))
        ET.SubElement(foils, "Foil_File_Name").text = filename
    script.find(".//T12_Range").text = f"{alpha},{alpha},1"
    write_xml(script, work / "script.xml")
    subprocess.run([args.flow5.resolve(), "-s", work / "script.xml"], cwd=work,
                   timeout=120, check=True)
    log, = work.glob("script_*/*.log")
    text = log.read_text(encoding="utf-8")
    matrix = text.split("Lateral state matrix")[1].strip().splitlines()[:4]
    results["flow5"] = mode([line.split() for line in matrix])
    results["flight"] = dict(damping=0.33, period=2*math.pi/(4.96*math.sqrt(1-0.33**2)))
    for solver in ("Foiley", "AVL", "flow5"):
        for metric in ("damping", "period"):
            results[solver][metric+"_error"] = results[solver][metric] - results["flight"][metric]
    print(json.dumps(results, indent=2))
    (work / "results.json").write_text(json.dumps(results, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("geometry", "mass", "work", "foiley", "avl", "flow5"):
        parser.add_argument("--"+name, type=Path, required=True)
    compare(parser.parse_args())
