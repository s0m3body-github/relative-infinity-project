"""Hold drive, preparation and observer fixed across the independent dynamics."""
from .. import pump,trials
import itertools
from rip_queue.parallel_reductions import parents

PATHS=(*pump.PERIODS,"fixed","fast2","fast5","fast12","fast30")


def setting(path):
    if path not in PATHS:
        raise ValueError(path)
    if path.startswith("fast"):
        return "fast",float(path[4:]),1
    return path,pump.PERIODS.get(path,50.),6 if path in pump.READINGS else 5


def observe(pos,tag,**out):
    fit=trials.fitted(pos)
    return dict(position=pos.tolist(),fit=fit,measurement=pump.score(tag,fit),**out)


def collect(recipe,axes,revision_group=None):
    packets,hashes=parents(recipe,revision_group)
    rows={}
    for p,files in packets:
        row=files["cycle.json"]
        key=tuple(p[k] for k in axes)
        if key in rows or row["parameters"]!=p or row["protocol"]!=list(setting(p["path"])):
            raise ValueError("unmatched drive or settings")
        if len(row["position"])!=row["protocol"][2]:
            raise ValueError("lost observations")
        rows[key]=row
    if set(rows)!=set(itertools.product(*axes.values())):
        raise ValueError("missing grid")
    return rows,hashes
