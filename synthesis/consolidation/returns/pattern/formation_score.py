"""A localized fraction alone cannot distinguish a slow dispersive pulse from a clock."""
from itertools import product
from rip_queue.science import evidence, verdict
from ...shear.summarize import collect
from . import formation as f


def evaluate():
    source = f.archive()
    rows,hashes = collect("recurring-formation-run",f.GRID,lambda r:r["inputs"]==source)
    groups,flags,candidates = {},[],[]
    for key in product(*list(f.GRID.values())[:3]):
        label = "/".join(key)
        grid = [rows[key+(h,)] for h in f.GRID["resolution"]]
        last = grid[-1]
        q = float(key[0].split("/")[1])
        a,b,c = last["early"],last["late"],grid[-2]["late"]
        tests = dict(account=max(abs(last["energy_change"]),abs(last["momentum_change"]))<.0005,
            containment=last["end"]["edge"]<1.e-9 and last["norm_error"]<1.e-8,
            refinement=abs(b["fraction"]-c["fraction"])<.01 and abs(b["observed"]-c["observed"])<.002,
            localized=b["fraction"]>.45 and b["variation"]<.05 and b["centre_min"]>.02,
            persistent=abs(a["fraction"]-b["fraction"])<.05 and abs(a["observed"]-b["observed"])<.01,
            oscillating=b["residual"]<.1 and b["rate"] is not None and abs(b["rate_difference"])<.01,
            profile=b["shape"] is not None and b["shape"]>.98 and 4*b["a"]<=q*1.02,
            conversion=b["left"]>0>b["right"])
        failures = [t for t,v in tests.items() if not v]
        issues = [t for t in failures if t in ("account","containment","refinement")]
        if issues:
            flags.append([label,issues])
        if not failures:
            candidates.append(label)
        groups[label] = dict(grid=grid,tests=tests,failures=failures,
            change=b["fraction"]-a["fraction"],step=b["fraction"]-c["fraction"])
    return dict(inputs=hashes,archive=source,groups=groups,flags=flags,candidates=candidates)


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
