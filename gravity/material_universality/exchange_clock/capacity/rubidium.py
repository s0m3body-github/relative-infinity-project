"""Cross the terrestrial isotope and eccentric-orbit tests at one calibration."""
import csv
import sys
import unittest
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from rip_queue.science import evidence,verdict
from . import boost as b

WORK={"phase":0,"inertia":1,"compensated":-1}
PATH=Path(__file__).resolve().parents[3]/"clock_state_weight"
with (PATH/"gps_clocks.csv").open() as f:
    OBS=next(r for r in csv.DictReader(f) if r["clock"]=="Combined")
with (PATH/"calibrations.csv").open() as f:
    CAL={r["quantity"]:float(r["value"]) for r in csv.DictReader(f)}
RATIO=CAL["nu"]*CAL["h_over_m"]/CAL["c"]**2


def predict(w,h,law):
    # First-order gravitational work W(a)=a+lambda*(x(a)-a).
    k=b.kernel(w)
    lam=WORK[law]
    aa,ab=[b.angle(h*b.masses[key],k) for key in ("Rb85","Rb87")]
    u,v=[(1-lam)*b.delta(a,k) for a in (aa,ab)]
    slope=b.slope(ab,k)
    clock=1+lam*(slope-1)
    def gps(norm):
        pred=1000*((clock/norm+slope)/2-1)
        return b.measured(float(OBS["alpha_units_1e-3"]),pred,
                          float(OBS["total_sigma_units_1e-3"]),1.96)
    # First-order in the small hyperfine gap delta a / x. Eliminate the
    # unobserved background force from the acceleration contrast.
    state_eta=RATIO*(slope-clock/(1+v))
    return dict(law=law,cycle=h*b.T_UNIT,gravity=clock,velocity=slope,gps=gps(1.),
                with_rb_meter=gps(1+v),isotopes=b.rb_score(1.e12*(u-v)/(1+(u+v)/2)),
                hyperfine=b.measured(.9,state_eta*1.e10,2.7,1.96))


def trial(n):
    rows={}
    for name in b.PROFILES:
        w=b.weights(n,name)
        anchor=b.crossing(b.kernel(w))["scale"]
        def li(h):
            z=b.laser(h,w)
            return z["predicted"]-z["observed"]+2*z["sigma"]
        lithium=brentq(li,0.,.004,xtol=1.e-14)
        cases={}
        for law in WORK:
            def at(x):return predict(w,x,law)
            thresholds={}
            for key in ("gps","with_rb_meter","isotopes"):
                def edge(h):return abs(at(h)[key]["z"])-1.96
                # A missing crossing in the scan is reported as null.
                samples=np.geomspace(1.e-9,.004,100)
                start=0.
                thresholds[key]=None
                for stop in samples:
                    if edge(stop)>0:
                        thresholds[key]=brentq(edge,start,stop,xtol=1.e-17)*b.T_UNIT
                        break
                    start=stop
            cases[law]=dict(crossings=thresholds,at_rb=at(anchor),at_li=at(lithium),
                            reference=at(0.),same_tick=at(.0001))
        rows[name]=dict(rows=cases,lithium=lithium*b.T_UNIT,anchor=anchor*b.T_UNIT)
    return dict(n=n,profiles=rows)


def reduce(packets):
    todo=set(b.STAGES)
    rows={}
    for p,f in packets:
        a=f["rubidium.json"]
        n=p["stages"]
        if n!=a["n"] or n not in todo or set(a["profiles"])!=set(b.PROFILES):
            raise ValueError("unexpected grid")
        todo.remove(n)
        for name,v in a["profiles"].items():
            m=v["rows"]
            np.testing.assert_allclose(m["phase"]["crossings"]["isotopes"],v["anchor"],rtol=1.e-6,atol=0.)
            if m["inertia"]["crossings"]["isotopes"] is not None:raise ValueError("universal force")
            if m["compensated"]["crossings"]["gps"] is not None:raise ValueError("compensation")
            rows[f"{n}/{name}"]=v
    if todo:raise ValueError("missing stages")
    return dict(records=rows,calibration=CAL,gap_fraction=RATIO)


if __name__=="__main__":
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("capacity-rubidium")
        evidence("readings",dict(reduce(packets),inputs=hashes))
    else:
        from . import test_rubidium
        suite=unittest.defaultTestLoader.loadTestsFromModule(test_rubidium)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():raise ValueError("clock transfer")
        evidence("rubidium",trial(int(sys.argv[1])))
    verdict("diagnostic")
