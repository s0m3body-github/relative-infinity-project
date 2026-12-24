"""Preserve nonmatches, unresolved stationary zeros and phase-independent local quantities."""
from rip_queue.science import evidence,verdict
from ...shear.summarize import collect
from . import scattering as s
from .review import read


def evaluate():
    source = s.archive()
    rows,hashes = collect("recurring-scattering-run",s.GRID,lambda r:r["inputs"]==source)
    groups,flags = {},[]
    for name in s.CASES:
        left,right = [rows[name,j] for j in s.GRID["scan"]]
        a,b = left["roots"],right["roots"]
        step = None if len(a)!=len(b) else max([0.]+[abs(x["a"]-y["a"]) for x,y in zip(a,b)])
        if step is None or step>1.e-6:
            flags.append([name,"stationary roots"])
        groups[name] = dict(initial=right["initial"],roots=b,step=step,previous=a)
    phases = {}
    for gap in s.g.GAPS:
        samples = [groups[gap+"/"+j] for j in s.g.PHASES]
        spread = {}
        for key in ("Q","E","P","K"):
            col = [r["initial"][key] for r in samples]
            spread[key] = max(col)-min(col)
        if max(spread.values())>1.e-9:
            raise ArithmeticError("phase-dependent initial integrals")
        phases[gap] = dict(spread=spread,angles=[[a["a"] for a in r["roots"]] for r in samples])
    prior = read("formation")["groups"]
    historical = {}
    for tag in ("equal1.4","plain2.8"):
        late = prior["0/2.4/smooth/"+tag[5:]]["grid"][-1]["late"]
        group = groups["gauss/"+tag]
        historical[tag] = dict(observed=late["observed"],finite_norm=late["rate"],
            stationary=[r["frequency"] for r in group["roots"]])
    return dict(inputs=hashes,archive=source,groups=groups,flags=flags,phases=phases,historical=historical)


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
