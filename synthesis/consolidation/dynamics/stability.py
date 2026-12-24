"""Audit radial modes and independent finite work variations on both mass branches."""
from itertools import product
from pathlib import Path
import sys
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from rip_queue.parallel_reductions import parents
from . import shell as s

STEPS = ("0.012","0.006","0.003")
OFFSETS = s.balance.OFFSETS
MODE = "shell-modes"
WORK = "shell-work"


def run(gas,offset,first,second):
    rows = []
    modes = first in s.MESH
    p = dict(gas=gas,offset=offset)
    p.update(dict(mesh=first,level=second) if modes else dict(shape=first,step=second))
    for star in s.anchors(gas,offset):
        bg = s.background(gas,star)
        if modes:
            op = s.operators(bg,int(second),first)
            data = {law:s.spectrum(op,law) for law in s.LAWS}
        else:
            samples = {"0.012":512,"0.006":1024,"0.003":2048}[second]
            data = s.perturb(bg,first,float(second),samples)
        rows.append(dict(index=star["index"],error=bg["error"],values=data))
    return dict(parameters=p,rows=rows,inputs=s.hashes())


def summarize(entries):
    expected = set(product(s.GAS,OFFSETS,s.MESH,s.LEVELS)) | set(product(s.GAS,OFFSETS,s.SHAPES,STEPS))
    if set(entries)!=expected:
        raise ValueError("incomplete radial or finite-work grid")
    samples = {}
    flags = []
    for gas,off in product(s.GAS,OFFSETS):
        for star in s.anchors(gas,off):
            idx = star["index"]
            key = "/".join([gas,off,str(idx)])
            modes = {}
            work = {}
            def read(a,b):
                return entries[gas,off,a,b][idx]["values"]
            for law in s.LAWS:
                sets = [read(m,n)[law] for m in s.MESH for n in s.LEVELS]
                end = [read(m,n)[law] for m in s.MESH for n in s.LEVELS[-2:]]
                fine = end[-1]
                err = max(abs(z/y-1) for row in end for z,y in zip(row["square"],fine["square"],strict=True))
                ref_err = max(max(row["diff"]) for row in end)
                good = err<.001 and (law!="boost" or ref_err<.001)
                if not good:
                    flags.append([key,law,"refinement"])
                modes[law] = dict(fine=fine,spread=err,reference_mismatch=ref_err,
                    stable=all(row["square"][0]>0 for row in end),
                    unstable=all(row["square"][0]<0 for row in end),
                    resolved=good,coarse_to_fine=[r["square"][0] for r in sets])
            for shape in s.SHAPES:
                series = [read(shape,step) for step in STEPS]
                worst = [max(r[k] for k in ("kinetic_error","strain_error","first_error")) for r in series]
                work[shape] = dict(fine=series[-1],error=worst)
                if worst[-1]>.002:
                    flags.append([key,shape,"mass variation"])
            samples[key] = dict(rising=star["rising"],mass=star["mass"],radius_m=star["radius_m"],
                                logg_z=star["logg_z"],modes=modes,work=work)
    frames = {law:max(abs(s.frame(c,u,v,law)) for c,u,v in product((.08,.24,.46),(-.21,0.,.21),
                  (-.8,-.25,.25,.8))) for law in s.LAWS}
    def fine(law):
        return [r["modes"][law] for r in samples.values()]
    return dict(flags=flags,frame_defect=frames,rows=samples,
        classifications={law:dict(stable=sum(x["stable"] for x in fine(law)),
        unstable=sum(x["unstable"] for x in fine(law)),
        superluminal=[k for k,r in samples.items() if r["modes"][law]["fine"]["sound2"]>1.],
        max_ref_error=max(x["reference_mismatch"] for x in fine(law))) for law in s.LAWS},
        slope_conflicts=[k for k,r in samples.items() if r["rising"]!=r["modes"]["boost"]["stable"]])


def main():
    if len(sys.argv)>1:
        evidence("reading",run(*sys.argv[1:]))
    else:
        packets,hashes = parents([MODE,WORK])
        entries = {}
        for p,files in packets:
            r = files["reading.json"]
            if r["parameters"]!=p or r["inputs"]!=s.hashes():
                raise ValueError("source or parameter drift")
            key = p["gas"],p["offset"],p.get("mesh",p.get("shape")),p.get("level",p.get("step"))
            if key in entries or [row["index"] for row in r["rows"]]!=[v["index"] for v in s.anchors(*key[:2])]:
                raise ValueError("missing or duplicate branch")
            entries[key] = r["rows"]
        evidence("summary",dict(inputs=hashes,archive=s.hashes(),**summarize(entries)))
    verdict("diagnostic")


if __name__=="__main__":
    main()
