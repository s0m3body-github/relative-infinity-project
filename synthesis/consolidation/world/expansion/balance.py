"""Fast-response predictions before integrating finite strain, heat and clocks."""
import unittest
from gravity.tungsten_phase.apparatus import G, G_SIGMA
from rip_queue.data import sha
from rip_queue.science import verdict, evidence
from . import rates as r

EARTH = r.read(r.HERE/"earth.json")
RESULTS = r.read(r.HERE/"rates_results.json")
CLOCK = RESULTS["clock"]["rows"]["matched"]
CAP = RESULTS["positive"][1]
MAX_HEAT = EARTH["thermal_TW"][0]+2*EARTH["thermal_TW"][1]
SOURCES = {**r.SOURCES,**{p:sha(r.HERE/p) for p in ("balance.py","balance.md","test_balance.py",
           "earth.json","rates_results.json")},"lab_G":sha(r.ROOT/"gravity/tungsten_phase/apparatus.py")}


def power(d,sigma=0):
    return EARTH["nominal_GM"]/(G+sigma*G_SIGMA)*EARTH["c"]**2*d/r.YEAR/1e12


def fractions(d,p,b):
    if min(d,p,b)<0:
        raise ValueError("negative energy")
    lo = max(0.,1-MAX_HEAT/(p*b)) if p*b else 0.
    hi = min(1.,CAP/(d*b)) if d*b else 1.
    return [lo,hi] if lo<=hi else None


def radius(rate):
    x,s = EARTH["radius_rate_mm_yr"]
    return r.compare(EARTH["radius_m"]*1000*rate,[x],[x-1.96*s,x+1.96*s])


def optical(rate,s=-1.,row=CLOCK):
    return r.compare(s*rate*1e17,[row["observed"]],row["band"])


def limit(h):
    p = power(h*h)
    return dict(bound=radius(0.),free=radius(h),uncompensated_clock=optical(h),
                one_day_TW=p/365.25,one_year_TW=p,power_G=[power(h*h,i) for i in (-2,2)],
                rapid_heat_years=MAX_HEAT/p,rapid_clock_years=CLOCK["C"][1]/(.45*h*h),
                rapid_solar_years=CAP/(h*h),max_b_for_year=MAX_HEAT/p,
                fast_partition=fractions(h*h,p,1.),linear_TW=power(h))


if __name__=="__main__":
    tests = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_balance")
    outcome = unittest.TextTestRunner(verbosity=2).run(tests)
    ok = outcome.wasSuccessful() and not RESULTS["flags"] and bool(outcome.testsRun)
    evidence("summary",dict(ok=ok,tests=outcome.testsRun,sources=SOURCES,
                            rows={k:limit(h) for k,h in r.H.items()}))
    verdict("diagnostic" if ok else "gap")
