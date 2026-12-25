"""One power offset per apparatus, one delay mixture for both detectors."""
import json
from math import sqrt
from pathlib import Path
from simulator import hoi
from ..reflector import noise
from ..reflector.batch import run, tests

HERE = Path(__file__).parent
REF = HERE.parent/"reflector"
FILES = ([HERE/name for name in ("test_common_power.py","writer-protocol.md","writer-push.json")]
         +[REF/name for name in ("noise.py","mirror-noise.json","mirror-hoi.json","regression.json",
                                   "hoi-fig1c.csv","hoi-fig2.csv","hoi-protocol.md","test_noise.py")]
         +["simulator/"+file+".py" for file in ("hoi","test_hoi","comparison","__main__","evidence")])
PARTS = ["tests","control",*noise.PREPS]+[f"band-{i}" for i in range(24)]
OBS = ((False,-132,.4,.51,.05),(True,-129,.8,2.31,.09))


def weights(center,side,y,e):
    if center==side:
        return (0.,1.) if abs(center-y)<=2*e else (2.,-1.)
    a,b = sorted((y+j*e-side)/(center-side) for j in (-2,2))
    return max(0.,a),min(1.,b)


def point(offset):
    printed = offset=="printed"
    def photons(p):
        return 10**((p+128)/10) if printed else hoi.photons(p+offset/100,hoi.FIRST)
    residuals = [abs(hoi.scattering(5120.,hoi.FIRST,photons(x))["saturated"])**2-y
                 for x,y in hoi.power_data()]
    rms = sqrt(sum(x*x for x in residuals)/len(residuals))
    lo,hi = 0.,1.
    error = 0.
    channels = []
    for trans,dbm,fixed,y,e in OBS:
        n = fixed if printed else photons(dbm)
        rec = hoi.correlator(n,trans)
        check = noise.cascade(n,trans,0.,False)
        zero,side = rec["filtered"],rec["side"]
        error = max(error,abs(zero-check["zero"]),abs(side-check["side"]),check["defect"])
        a,b = weights(zero,side,y,e)
        lo,hi = max(lo,a),min(hi,b)
        delta = rec["jitter"]-y
        channels.append(dict(dbm=dbm,N=n,zero=zero,side=side,signed=delta,z=delta/e))
    equal = all(abs(ch["z"])<=2 for ch in channels)
    ok = error<1.e-9 and equal==(lo<=1/3<=hi) and len(residuals)==41
    return dict(centidB=offset,power_residuals=residuals,rms=rms,
                channels=channels,weights=[lo,hi] if lo<=hi else None,check=error,
                equal=equal,joint=equal and rms<.05,flags=[] if ok else ["cross-check"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_common_power",noise.__package__+".test_noise","simulator.test_hoi")
    if part in noise.PREPS:
        return noise.combined(part)
    if part=="control":
        archive = json.loads((REF/"mirror-noise.json").read_bytes())["results"]
        err = max(abs(x["signed"]-y["signed"]) for key in noise.TRIALS
                  for x,y in zip(noise.evaluate(key)["rows"],archive[key]["rows"],strict=True))
        weak = abs(hoi.scattering(5120.,hoi.FIRST,0.)["linear"])**2
        residuals = [weak-y for x,y in hoi.power_data()]
        linear = dict(power_residuals=residuals,rms=sqrt(sum(x*x for x in residuals)/len(residuals)),
                      z=[(1-y)/e for _,_,_,y,e in OBS])
        printed = point("printed")
        return dict(archive_defect=err,weak=weak,linear=linear,printed=printed,
                    flags=[] if err<1.e-9 and weak<.01 and not printed["flags"] else ["historical"])
    trials = [point(i) for i in range(-100+int(part.split("-")[1]),101,24)]
    return dict(points=trials,flags=[v["centidB"] for v in trials if v["flags"]])


def review(rows):
    points = {p["centidB"]:p for row in rows.values() for p in row.get("points",[])}
    def ranges(test):
        segments = []
        for i in sorted(points):
            if test(points[i]):
                if segments and i==segments[-1][1]+1:
                    segments[-1][1] = i
                else:
                    segments.append([i,i])
        return segments
    return dict(grid_centidB=[-100,100],sorted_channels=["reflected","transmitted"],
                saturation=ranges(lambda p:p["rms"]<.05),equal_jitter=ranges(lambda p:p["equal"]),
                joint=ranges(lambda p:p["joint"]),
                variable_joint=ranges(lambda p:p["rms"]<.05 and p["weights"] is not None),
                SI_weights=points[0]["weights"],agreement=max(v["check"] for v in points.values()),
                flags=[] if sorted(points)==list(range(-100,101)) else ["grid"])


if __name__=="__main__":
    run("observer-common-power",PARTS,FILES,evaluate,review)
