"""Apply the predeclared detector, conservation and missing-reaction checks."""
import json
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from .local import RECIPE, AREA

SOLVERS = ("fft", "fd")
ORDER = ("q","s","X","phase","amplitude","f")


def status(size, deviation, eps):
    if size-deviation > 2*eps:
        return "disjoint"
    if size+deviation <= 2*eps:
        return "overlap"
    return "open"


def maxabs(a):
    return float(np.max(np.abs(a)))


def contrast(rows, columns):
    def delta(m,n,b=2,width=24):
        key = f"_{m}_{n}_{b}_{width}"
        return (np.array(rows["p1"+key]["signals"])-np.array(rows["p0"+key]["signals"]))[:,columns]
    y = delta("fft",128)
    others = [delta("fd",128), delta("fft",64), delta("fd",64),
              delta("fft",64,4), delta("fft",64,2,40)]
    spread = 4*max(maxabs(y-a) for a in others)+1e-10
    changes = {m:[maxabs(delta(m,n)-delta(m,2*n)) for n in (32,64)] for m in SOLVERS}
    converged = all(b<a or b<1e-9 for a,b in changes.values())
    late = y[16:]
    i,j = np.unravel_index(abs(late).argmax(),late.shape)
    ok = np.flatnonzero(abs(late).max(axis=1)-spread > 2e-6)
    return dict(allowance=spread, changes=changes, converged=converged,
                first=(int(ok[0])+16)/8 if ok.size and converged else None,
                peak_time=(int(i)+16)/8, peak_channel=ORDER[columns[j]],
                signed_peak=float(late[i,j]), trace=y.tolist(),
                decision=status(maxabs(late),spread,1e-6) if converged else "open")


def compare(rows):
    flags = []
    panels = {k:contrast(rows,v) for k,v in
              {"detector":[0,1],"centroid":[2],"clock":[3]}.items()}
    checks, omission, limit = {}, {}, {}
    for method in SOLVERS:
        for n in (64,128):
            label = f"{method}_{n}_2_24"

            def row(case):
                return rows[case+"_"+label]

            def signal(case):
                return np.array(row(case)["signals"])

            p0,p1 = signal("p0"),signal("p1")
            quiet = signal("quiet")
            q0 = quiet[:, :4].copy()
            q0[:,3] -= np.cos(.85)*np.arange(49)/8
            defects = dict(reversal=maxabs(signal("reverse")[:,:4]-p1[:,:4]*[-1,-1,1,1]),
                           quiet=maxabs(q0), no_interaction=maxabs(signal("free")[:,:4]-p0[:,:4]),
                           conjugate=maxabs((signal("plus")-signal("minus"))[:,:3]))
            checks[label] = dict(defects=defects,
                                 conjugate_clock=maxabs((signal("plus")-signal("minus"))[:,3]))
            if max(defects.values())>1e-7:
                flags.append("symmetry_"+label)
            if n==128:
                for p in ("p0","p1"):
                    item = row(p)
                    if item["early"]>1e-8:
                        panels["detector"]["decision"]="early-signal"
                        flags.append("early_"+p+"_"+label)
                    if item["amplitude"]<.05 or item["max_step"]>=np.pi/2:
                        panels["clock"]["decision"]="invalid-tap"
                        flags.append("clock_"+p+"_"+label)
                    for key,v in item["peak"].items():
                        if v>=1e-6:
                            flags.append(key+"_"+p+"_"+label)
            if method == "fft":
                diff = signal("open1")-signal("open0")
                drift = [row("open"+p)["peak"]["H"] for p in ("0","1")]
                omission[label] = dict(record=maxabs(diff[:,:2]),motion=maxabs(diff[16:,2]),energy=drift)
                if maxabs(diff[:,:2])>1e-10 or maxabs(diff[16:,2])<=2e-6 or max(drift)<=1e-5:
                    flags.append("one_way_"+label)
                for p in ("0","1"):
                    baseline = signal("open"+p)
                    for f in (1,4,16,64):
                        case = "p"+p+("x"+str(f) if f>1 else "")
                        readings = signal(case)
                        readings[:,[0,1,5]] /= np.sqrt(f)
                        limit[case+"_"+label] = dict(
                            initial=row(case)["initial"]["actuator"],
                            max_errors=dict(zip(ORDER,np.max(abs(readings-baseline),axis=0).tolist())),
                            peak=row(case)["peak"])
    flags.extend(k for k,v in panels.items() if v["decision"]!="disjoint")
    return dict(panels=panels, checks=checks, omission=omission, limit=limit, flags=flags)


def reduce_trials():
    packets, inputs = parents(RECIPE)
    rows = {p["part"]:files["reading.json"] for p, files in packets}
    recipe = AREA.parents[2]/"rip_queue"/"recipes"/(RECIPE+".json")
    wanted = json.loads(recipe.read_bytes())["parameters"]["part"]["choices"]
    lost = [key for key in wanted if key not in rows or "lost" in rows[key]]
    report = dict(flags=lost) if lost else compare(rows)
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("local","vector","pulse","stream")])
    tests = unittest.TextTestRunner(verbosity=2).run(suite)
    if not tests.wasSuccessful():
        report["flags"].append("tests")
    files = ("local.py","local_fd.py","local_score.py","test_local.py","public_local_push.json",
             "local-forecast.md","local-review.md")
    evidence("summary",dict(**report,inputs=inputs,rows=rows,tests=tests.testsRun,
                             failures=[str(v[0]) for v in tests.failures+tests.errors],
                             sources={f:sha(AREA/f) for f in files},order=ORDER))
    verdict("gap" if report["flags"] else "diagnostic")
