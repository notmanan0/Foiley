"""Component tests at the matched Ultra Stick flight point; see mechanisms.md."""
import argparse
import copy
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET

import numpy as np


def vector(values):
    return dict(zip("xyz", values))


def rectangular_body(xml, spacing):
    """Loft the lab's full rectangular FLATPANELS contours, including end caps."""
    stations = []
    for frame in ET.parse(xml).findall("Plane/body/frame"):
        points = np.array([list(map(float, p.text.split(","))) for p in frame.findall("point")]) * 0.0254
        x, half_width, top = points[:, 0].mean(), points[:, 1].max(), points[:, 2].max()
        if half_width > 0:
            stations.append(np.array([x, half_width, points[:, 2].min(), top]))
    rings = []
    for start, end in zip(stations, stations[1:]):
        count = int(np.ceil((end[0] - start[0]) / spacing))
        rings.extend(np.linspace(start, end, count, endpoint=False))
    rings.append(stations[-1])
    # Ring normal is +x. Side panels and both caps point outward.
    layers = []
    for x, w, bottom, top in rings:
        corners = np.array([[x, -w, bottom], [x, w, bottom], [x, w, top], [x, -w, top]])
        layers.append(np.concatenate([np.linspace(a, b, 4, endpoint=False)
                      for a, b in zip(corners, np.roll(corners, -1, axis=0))]))
    triangles = []
    for a, b in zip(layers, layers[1:]):
        for i in range(len(a)):
            j = (i + 1) % len(a)
            triangles.extend([(a[i], a[j], b[j]), (a[i], b[j], b[i])])
    for perimeter in (layers[0][::-1], layers[-1]):
        centre = perimeter.mean(axis=0)
        for a, b in zip(perimeter, np.roll(perimeter, -1, axis=0)):
            triangles.append((centre, a, b))
    return dict(name="UMN rectangular fuselage", position=vector([0, 0, 0]), frames=[],
                exponent=2., nx=0, nh=0, mass=0., nurbs=None,
                triangles=[[vector(p) for p in tri] for tri in triangles])


def metrics(matrix, alpha, mass_matrix):
    c, s = np.cos(alpha), np.sin(alpha)
    transform = np.eye(4)
    transform[1:3, 1:3] = [[c, -s], [s, c]]
    transform[3, 3] = 1/c
    explicit = transform @ matrix @ np.linalg.inv(transform)
    prime = mass_matrix @ explicit
    eig = np.linalg.eigvals(matrix)
    oscillations = [p for p in eig if p.imag > 1e-6]
    result = dict(Nv=prime[2, 0], Nr=prime[2, 2], Yv=prime[0, 0],
                  Lr=prime[1, 2], eigenvalues=[[z.real, z.imag] for z in eig])
    if len(oscillations) == 1:
        z = oscillations[0]
        result.update(zeta=-z.real/abs(z), period=2*np.pi/z.imag)
    return result


def main(args):
    project = json.loads(args.project.read_text())
    template = project["plane_polars"].pop()["def"]
    alpha = np.radians(template["range"]["from"])
    inertia = template["inertia"]
    mass_matrix = np.eye(4)
    mass_matrix[1, 2] = -inertia["ixz"]/inertia["ixx"]
    mass_matrix[2, 1] = -inertia["ixz"]/inertia["izz"]
    args.work.mkdir(parents=True, exist_ok=True)
    results = {}
    for name, method, fin_height, body, spacing in [
        ("base", "Vlm1", 1, False, .04), ("no_fin", "Vlm1", 0, False, .04),
        ("shorter_fin", "Vlm1", .8, False, .04), ("taller_fin", "Vlm1", 1.2, False, .04),
        ("ring", "Vlm2", 1, False, .04), ("panel_off", "Panel", 1, False, .04),
        ("panel_on", "Panel", 1, True, .04), ("panel_on_finer_body", "Panel", 1, True, .02),
        ("exposed_fin", "Vlm1", 1, False, .04),
        ("gap_1mm", "Vlm1", 1, False, .04), ("gap_5mm", "Vlm1", 1, False, .04),
        ("ring_gap_1mm", "Vlm2", 1, False, .04), ("ring_gap_5mm", "Vlm2", 1, False, .04),
        ("tail_off", "Vlm1", 1, False, .04), ("ring_tail_off", "Vlm2", 1, False, .04),
        ("fine", "Vlm1", 1, False, .04), ("ring_fine", "Vlm2", 1, False, .04),
        ("tri_off", "TriPanel", 1, False, .04), ("tri_on", "TriPanel", 1, True, .04),
    ]:
        d = args.work/name
        d.mkdir(exist_ok=True)
        model = copy.deepcopy(project)
        plane = model["planes"][0]
        fin, = [w for w in plane["wings"] if w["kind"] == "Fin"]
        if fin_height:
            for sec in fin["sections"]:
                sec["y"] *= fin_height
        else:
            plane["wings"].remove(fin)
        if "gap" in name:
            fin["position"]["z"] += .001 if "1mm" in name else .005
        if name.endswith("tail_off"):
            plane["wings"] = [w for w in plane["wings"] if w["kind"] != "Elevator"]
        if name in ("fine", "ring_fine"):
            for wing in plane["wings"]:
                for sec in wing["sections"]:
                    for key in ("nx", "ny"):
                        sec[key] = round(1.5 * sec[key])
        if name == "exposed_fin":
            # Horizontal slice approximating the body roof near the aerodynamic centre.
            root, tip = fin["sections"]
            cut = .027
            fraction = cut / tip["y"]
            for key in ("offset", "chord"):
                root[key] += fraction * (tip[key] - root[key])
            fin["position"]["z"] += cut
            tip["y"] -= cut
        if body:
            plane["fuses"] = [rectangular_body(args.geometry, spacing)]
        (d/"input.foiley").write_text(json.dumps(model))
        definition = dict(template, method=method, include_fuse=body)
        study = {"save":"out.foiley","steps":[{"import":"input.foiley"},{"plane_polar":{"def":definition}}]}
        (d/"study.json").write_text(json.dumps(study))
        subprocess.run([args.foiley.resolve(),"-q","run","study.json"],cwd=d,check=True,
                       stdout=subprocess.DEVNULL)
        polar = json.loads((d/"out.foiley").read_text())["plane_polars"][-1]
        point, = polar["points"]
        matrix = np.asarray(point["stability"]["a_lat"])
        results[name] = dict(metrics(matrix, alpha, mass_matrix), unknowns=polar["unknowns"],
                             cl=point["cl"], cm=point["cm"], matrix=matrix.tolist())
        print(name, {k:round(v,4) for k,v in results[name].items() if isinstance(v,float)}, flush=True)
        (args.work/"native.json").write_text(json.dumps(results,indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("foiley","geometry","project","work"):
        parser.add_argument("--"+key,type=Path,required=True)
    main(parser.parse_args())
