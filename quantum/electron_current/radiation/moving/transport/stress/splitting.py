"""Run both field signs before referring to any linear prediction."""
from pathlib import Path

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .spectrum import Ring

HERE = Path(__file__).parent
FILES = [HERE/name for name in ("spectrum.py","rule.py","test_ring.py","protocol.md",
                                 "forecast-push.json","response.py","continuum.py")]
Q = {"low":2.5,"null":2.59951690178,"high":2.65}
LABELS = ["bare-low","bare-null","bare-high","half-low","half-null","half-high",
          "frozen-null","matched-null"]
PARTS = ["tests",*(f"{key}-{n}-{r}" for key in LABELS for n in (48,24,12) for r in (128,64,32))]
STEPS = (.002,.001,.0005)


def field(law,q,n,r):
    ring = Ring(q,n,r)
    correction = 0.
    if law=="matched":
        # Coefficient from the flat high-momentum kernel only.
        from .response import cutoff
        correction = cutoff()
    flat = ring.solve(0.,law,correction)
    energy = (flat["even"]+flat["odd"])/2
    exchange = abs(flat["even"]-flat["odd"])
    samples = []
    slopes = []
    for eps in STEPS:
        plus,minus = [ring.solve(a,law,correction) for a in (eps,-eps)]
        exchange = max(exchange,abs(plus["even"]-minus["odd"]),abs(plus["odd"]-minus["even"]))
        even = plus["even"]-plus["odd"]
        odd = minus["even"]-minus["odd"]
        slopes.append((even-odd)/(2*eps*energy))
        samples.extend((plus,minus))
    first,last = [(4*b-a)/3 for a,b in zip(slopes,slopes[1:])]
    rows = [flat,*samples]
    flags = []
    if exchange>=1e-9:
        flags.append("parity")
    return dict(Q=q,law=law,n=n,periods=r,h=ring.h,length=ring.length,lambda_flat=ring.lam,
                static_bound=min(z["margin"] for z in rows),
                isolated=min(z["threshold"]-max(z["even"],z["odd"]) for z in rows),
                flat=flat,samples=samples,slopes=slopes,exchange=exchange,
                coarse=first,fine=last,field_error=abs(first-last),flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_ring")
    law,key,n,r = part.split("-")
    return field(law,Q[key],int(n),int(r))


def review(rows):
    # All spectra are now frozen in the parent receipts.
    from .response import Zone
    from .continuum import reading
    comparisons,flags = {},[]
    for name in LABELS:
        law,slot = name.split("-")
        q = Q[slot]
        levels = []
        for n in (12,24,48):
            small,middle,large = [rows[f"{name}-{n}-{r}"] for r in (32,64,128)]
            predicted = Zone(large["h"]).probe(q)[law]
            levels.append(dict(n=n,slope=large["fine"],zone=predicted,
                               zone_error=abs(large["fine"]-predicted),
                               early_box=abs(middle["fine"]-small["fine"]),
                               box=abs(large["fine"]-middle["fine"]),field=large["field_error"]))
        z = levels[-1]
        control = reading(q)
        target = None if law=="frozen" else control["half" if law=="half" else "minimal"]
        err = abs(target-z["slope"]) if target is not None else None
        allowance = z["field"]+z["box"]+z["zone_error"]
        good = z["field"]<1e-7 and z["box"]<2e-6 and z["zone_error"]<2e-7
        if target is not None:
            good &= err<1e-5
        if slot=="null" and law in ("bare","matched"):
            good &= abs(z["slope"])<2e-6
        elif law=="frozen":
            good &= abs(z["slope"])>.01+allowance
        else:
            good &= (1 if target>0 else -1)*z["slope"]>allowance
        if not good:
            flags.append(name)
        comparisons[name] = dict(levels=levels,target=target,error=err,allowance=allowance)
    runs = [rows[p] for p in PARTS if p!="tests"]
    return dict(flags=flags,comparisons=comparisons,count=len(runs),
                doublets=sum(len(z["samples"])+1 for z in runs),
                parity=max(z["exchange"] for z in runs),margin=min(z["static_bound"] for z in runs),
                isolated=min(z["isolated"] for z in runs))


if __name__=="__main__":
    run("emitter-splitting",PARTS,FILES,evaluate,review)
