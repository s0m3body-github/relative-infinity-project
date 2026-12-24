"""Separate rate, return contrast, flux, transport and a conditional laser observable."""
from itertools import product
import json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from ...shear.summarize import collect
from . import motion as m

ION = Path("gravity/material_universality/exchange_clock/capacity/data/drift.json")


def ion(a,d):
    record = json.loads(ION.read_text())["nominal"]
    def read(q,share):
        # Ratio of the geometric means of the two opposed laser frequencies.
        # Use the exact continuum identity instead of a ppb stencil estimate.
        x,y = [a*(1+2*share*np.sinh(q[k])**2) for k in ("y0","y1")]
        return float(-2.e9*np.sin((y+x)/2)*np.sin((y-x)/2)/np.cos(x))
    out = {}
    for key,ref in zip(("slow","fast"),record["standard"],strict=True):
        q = record[key]
        if q["observed"]!=ref["observed"] or q["sigma"]!=ref["sigma"] or ref["predicted"]!=0:
            raise ValueError("unmatched prior laser score")
        forecast = read(q,d)
        z = (forecast-q["observed"])/q["sigma"]
        edge = brentq(lambda x:read(q,x)-q["observed"]+2*q["sigma"],0,1,xtol=1.e-15)
        out[key] = dict(predicted=forecast,z=z,inside=abs(z)<=2,reference=ref,max_share=edge)
    return out


def evaluate():
    source = sha(Path(m.__file__))
    rows,hashes = collect("recurring-motion-run",m.GRID,lambda r:r["source"]==source and r["duration"]==44)
    out,flags = {},[]
    for law,angle in product(m.D,m.ANGLES):
        name = law+"/"+angle
        subset = {k:[rows[law,angle,k,n] for n in m.MESH] for k in m.CASES}
        def best(mode):
            return subset[mode][-1]
        rest = best("branch/0")
        def compare(k):
            a,b,c = subset[k]
            tiny = abs(c["speed"])>=1 or c["contrast"]<.05
            result = dict(record=c,changes={key:[b[key]-a[key],c[key]-b[key]] for key in
                          ("rate","energy_speed","speed","width","contrast","reunion","coherent")})
            if not tiny:
                result["versus_rest"] = c["rate"]/rest["rate"]-np.sqrt(1-c["speed"]**2)
            return result
        controls = {k:compare(k) for k in subset}
        branches = [best("branch/"+s) for s in m.IMPULSES]
        signed = best("branch/0.4")
        a = float(angle)
        d = m.fraction(law)
        expected = 1+4*d*(1-a/np.tan(a))
        inertia = [(best("branch/"+s)["P"]-best("branch/-"+s)["P"])/(
                   best("branch/"+s)["speed"]-best("branch/-"+s)["speed"])/rest["initial"]["E"]
                   for s in ("0.1","0.4","0.55")]
        drift = max(abs(r["speed_error"]) for r in branches)
        clock = max(abs(r["clock_error"]) for r in branches)
        weak = max(abs(r["speed"]-r["energy_speed"]) for r in branches)
        undo = min(best("undo/"+k)["reunion"] for k in ("-0.4","0.4"))
        parity = max(abs(best("branch/"+s)["speed"]+best("branch/-"+s)["speed"])
                     for s in ("0.1","0.4","0.55"))
        for test,ok in (("current",drift<.002),("clock",clock<.002),("centres",weak<.002),
                        ("reflection",parity<1.e-8),("inverse",undo>1-1.e-9),
                        ("edge",max(r["edge"] for r in branches)<1.e-9),
                        ("norm",max(r["charge_error"] for r in branches)<1.e-8),
                        ("coherence",min(r["coherent"] for r in branches)>.999)):
            if not ok:
                flags.append([name,test])
        out[name] = dict(records=controls,conditional=ion(a,d),speed_error=drift,clock_error=clock,
            centre_difference=weak,undo=undo,parity=parity,secants=inertia,inertia_limit=expected,
            flux_minus_momentum=signed["initial"]["flux"]-signed["P"],
            phase_difference=controls["branch/0.4"]["versus_rest"])
    return dict(inputs=hashes,source=source,ion=sha(ION),flags=flags,groups=out)


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
