"""One forward calibration, with both early widths and the 1D histogram."""
from itertools import product
import sys
import unittest

from rip_queue.science import evidence, verdict
from . import tagloss as t

GRID = tuple(product(t.SITES+(320,400), t.ANGLES+(-300,-240,-210,195,210,240,270,300)))
SPIN = tuple(sorted(set(t.SPIN).union(i/1000 for i in range(210,501,10))))
SE = {k:[float(r["se"]) if r["se"] else None for r in t.w.POSITIONS if r["panel"]==k]
      for k in t.PANELS}


def select(scores):
    """Minimize the worse relative RMS degradation. Both minima must be positive."""
    targets = ("training","early")
    def ties(values):
        best = min(values.values())
        return sorted(k for k,v in values.items() if v<=best+1.e-13)
    def loss(k):
        return max(scores[k][name]/floor[name] for name in targets)
    floor = {name:min(z[name] for z in scores.values()) for name in targets}
    if min(floor.values())<=0:
        raise ValueError("relative comparison requires positive floors")
    costs = {k:loss(k) for k in scores}
    return dict(floor=floor,penalty=min(costs.values()),joint=ties(costs),
        **{name:ties({k:z[name] for k,z in scores.items()}) for name in targets})


def trial(i,spins=SPIN):
    site,angle = GRID[i]
    return dict(key=[site,angle],rows=[t.forecast(p,site/1000,angle/1000) for p in spins])


def readout(r,score):
    delta,pulls = {},{}
    for panel,pred in {**r["panels"],**r["returns"]}.items():
        name = "4B" if panel in t.INVERSE else panel
        delta[panel] = (pred-t.OBS[name]).tolist()
        pulls[panel] = [d/s if s else None for d,s in zip(delta[panel],SE[name])]
    return dict(r,score=score,delta=delta,pulls=pulls,width_error=(r["widths"]-t.WIDTH).tolist())


def reduce(packets, grid=GRID, spins=SPIN):
    todo = set(range(len(grid)))
    rows = {}
    for params,files in packets:
        i = int(params["block"])
        a = files["tags.json"]
        if i not in todo or grid[i]!=tuple(a["key"]) or len(a["rows"])!=len(spins):
            raise ValueError("inconsistent channel grid")
        todo.remove(i)
        site,angle = grid[i]
        for pc,r in zip(spins,a["rows"]):
            if (r["ps"],r["bias"],r["pc"])!=(site/1000,angle/1000,pc):
                raise ValueError("wrong channel")
            rows[site,angle,pc] = r
    if todo:
        raise ValueError("incomplete")
    scores = {k:t.score(v) for k,v in sorted(rows.items())}
    selection = {}
    for label,check in (("all",lambda s,a,p:True),
                        ("excitation_proxy",lambda s,a,p:s<=30),
                        ("nominal",lambda s,a,p:a==0),
                        ("old",lambda s,a,p:s in t.SITES and a in t.ANGLES and p in t.SPIN),
                        ("old_proxy",lambda s,a,p:s<=30 and a in t.ANGLES and p in t.SPIN)):
        pool = {k:v for k,v in scores.items() if check(*k)}
        if not pool:
            continue
        choices = select(pool)
        for key in ("training","early","joint"):
            choices[key] = [readout(rows[k],scores[k]) for k in choices[key]]
        selection[label] = dict(choices,count=len(pool))
    return dict(selection=selection,count=len(scores),observations=t.w.POSITIONS,widths=t.w.WIDTHS,
                bounds=t.bounds(),training=[[s,a,p,v["training"],v["early"]] for (s,a,p),v in scores.items()],
                columns=["site_milli","bias_mrad","spin","training","early"])


def main(block):
    if block=="test":
        from . import test_tagloss, test_joint_tags
        tests = unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(mod)
                                   for mod in (test_tagloss,test_joint_tags))
        if not unittest.TextTestRunner().run(tests).wasSuccessful():
            raise AssertionError("calibration tests")
        evidence("preview",trial(0))
    elif block=="score":
        from rip_queue.parallel_reductions import parents
        packets,hashes = parents("capacity-joint-tags")
        evidence("joint",dict(reduce(packets),inputs=hashes))
    else:
        evidence("tags",trial(int(block)))
    verdict("diagnostic")


if __name__=="__main__":
    main(sys.argv[1])
