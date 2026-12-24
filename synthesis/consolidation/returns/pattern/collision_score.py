"""Signed scattering at each side with a matched isolated pulse and spatial reversal."""
from itertools import product
import numpy as np
from rip_queue.science import evidence,verdict
from ...shear.summarize import collect
from . import collision as c


def angle(y):
    return float(np.angle(np.exp(1j*y)))


def evaluate():
    source = c.archive()
    rows,hashes = collect("recurring-collision-run",c.GRID,
        lambda r:r["inputs"]==source and r["duration"]==116 and r["distance"]==20)
    groups,flags = {},[]
    for law,s,tag in product(c.m.D,c.GRID["speed"],c.PAIRS):
        label = "/".join((law,s,tag))
        a,b = c.PAIRS[tag]
        cases = {}
        for j in range(4):
            grid = []
            for n in c.GRID["resolution"]:
                r = rows[law,s,f"{tag}/{j}",n]
                entry = dict(energy=r["energy"],momentum=r["momentum"],norm=r["charge"],
                    edge=r["end"]["edge"],trapped=r["trapped"],peak=r["peak"])
                for side,sign,z,offset,i in (("right",1,a,0,0),("left",-1,b,j*np.pi/2,1)):
                    isolated = rows[law,s,"alone/"+str(round(100*z)),n]
                    baseline = isolated["right"]
                    hit = r[side]
                    delta = hit["peak"]*sign-baseline["peak"]
                    v = isolated["final_slopes"][0]
                    entry[side] = dict(advance=delta,delay=-delta/v,
                            phase=angle(hit["phase"]-baseline["phase"]-offset),
                            shape=hit["shape"],local=hit["local"],fraction=hit["fraction"],
                            desired=z/(a+b),outgoing=r["final_slopes"][i]*sign,isolated=v)
                grid.append(entry)
            measures = {}
            for side in ("left","right"):
                u,v,w = (g[side] for g in grid)
                margin = abs(w["advance"]-v["advance"])
                measures[side] = dict(**w,mesh=margin,phase_mesh=abs(angle(w["phase"]-v["phase"])),
                    resolved=bool(w["shape"]>.98 and w["local"]>.20 and w["outgoing"]>0
                    and grid[-1]["trapped"]<.02 and abs(w["advance"])>5*margin
                    and abs(grid[-1]["energy"])<.001 and abs(grid[-1]["momentum"])<.001))
            if grid[-1]["norm"]>1.e-8 or grid[-1]["edge"]>1.e-8:
                flags.append([label,j,"norm or boundary"])
            if law=="0" and min(v["shape"] for v in measures.values())<.99:
                flags.append([label,j,"integrable overlap"])
            cases[str(j)] = dict(grid=grid,**measures)
        mirror = None
        if a==b:
            mirror = max(abs(cases[str(j)]["left"]["advance"]-
                             cases[str((-j)%4)]["right"]["advance"]) for j in range(4))
            if mirror>1.e-6:
                flags.append([label,"reflection"])
        groups[label] = dict(cases=cases,mirror=mirror,
            spread=float(np.ptp([r["right"]["advance"] for r in cases.values()])),
            largest_energy=max(abs(r["grid"][-1]["energy"]) for r in cases.values()))
    return dict(inputs=hashes,archive=source,groups=groups,flags=flags)


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
