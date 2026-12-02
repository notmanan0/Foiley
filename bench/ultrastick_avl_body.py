"""Independent slender-body check using an area-equivalent AVL body."""
import argparse
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import xml.etree.ElementTree as ET

import numpy as np
from ultrastick_components import metrics


def run(args):
    original = (args.matched / "case.avl").read_text()
    alpha = json.loads((args.matched / "results.json").read_text())["alpha"]
    frames = []
    for frame in ET.parse(args.geometry).findall("Plane/body/frame"):
        pts = np.array([list(map(float,p.text.split(","))) for p in frame.findall("point")])*0.0254
        w, h = np.ptp(pts[:,1]), np.ptp(pts[:,2])
        if w*h > 0:
            frames.append((pts[0,0], (pts[:,2].max()+pts[:,2].min())/2, math.sqrt(w*h/math.pi)))
    # Use short, resolved nose and tail tapers for AVL's smooth slender-body representation.
    length = frames[-1][0]-frames[0][0]
    results = {}
    for name, count, taper in [("off",0,.05),("on",24,.05),("finer",48,.05),("long_taper",32,.10)]:
        d = args.work/name
        d.mkdir(parents=True, exist_ok=True)
        shutil.copy(args.matched/"case.mass",d/"case.mass")
        stations = list(frames)
        nose, tail = stations[0], stations[-1]
        stations[0] = (nose[0]+taper*length,nose[1],nose[2])
        stations[-1] = (tail[0]-taper*length,tail[1],tail[2])
        stations = [(nose[0],nose[1],0),*stations,(tail[0],tail[1],0)]
        x = np.array([a for a,b,c in stations])
        grid = np.linspace(x[0],x[-1],101)
        centre = np.interp(grid,x,[b for a,b,c in stations])
        radius = np.interp(grid,x,[c for a,b,c in stations])
        outline = list(zip(grid[::-1],(centre+radius)[::-1]))+list(zip(grid[1:],(centre-radius)[1:]))
        (d/"body.dat").write_text("Equivalent circular sections\n"+"\n".join(f"{a:.8f} {b:.8f}" for a,b in outline)+"\n")
        geometry = original + (f"\nBODY\nBody\n{count} 1\nBFILE\nbody.dat\n" if count else "")
        (d/"case.avl").write_text(geometry)
        cmds=["load case.avl","mass case.mass","mset","0","oper",f"a a {alpha}","m","v 19",
              f"e {alpha}","","x","sb","derivatives.sb","","mode","s","matrix.sys","","quit"]
        for f in ["derivatives.sb","matrix.sys"]:
            (d/f).unlink(missing_ok=True)
        proc=subprocess.run([args.avl.resolve()],cwd=d,input="\n".join(cmds)+"\n",text=True,
                            stdout=subprocess.PIPE,check=True,timeout=90)
        (d/"run.log").write_text(proc.stdout)
        text=(d/"derivatives.sb").read_text()
        def coeff(key):
            return float(re.search(rf"\b{key}\s*=\s*([-+\d.Ee]+)",text)[1])
        # SB is in body axes. v is normalized by V and r by b/(2V).
        area,span,speed,rho,izz=.31,1.27,19.,1.225,.162
        scale=.5*rho*speed*area*span/izz
        lat=np.loadtxt(d/"matrix.sys",skiprows=2)[4:8,4:8]
        modal=metrics(lat,0.,np.eye(4))
        row={key: modal[key] for key in ("eigenvalues", "zeta", "period")}
        row.update(Nv=scale*coeff("Cnv"),Nr=scale*(span/2)*coeff("Cnr"))
        results[name]=row
        print(name,row,flush=True)
    (args.work/"body.json").write_text(json.dumps(results,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    for key in ("matched","geometry","avl","work"):
        parser.add_argument("--"+key,type=Path,required=True)
    run(parser.parse_args())
