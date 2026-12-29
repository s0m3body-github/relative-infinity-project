"""Check the real path and several observationally indistinguishable controls."""
from .batch import submit,tests
from .route import twins,check

PARTS = [str(n) for n in range(65)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.twins.test_route",
                     "foundations.agency.through.feedback.test_echo")
    i = int(k)
    if i<32:
        h,d = divmod(i,8)
        return check(h+1,2*d+2)
    return twins(i-32,32)


def review(rows):
    a,b = ([rows[k] for k in ks] for ks in (PARTS[:32],PARTS[32:]))
    v = {k:sum(r[k] for r in b) for k in ("checked","recovered","alias")}
    flags = [] if v["recovered"]==1320 and v["alias"]==640 else ["calibration"]
    if any(r["echo"]!=[20,5,0,20,0] for r in b):
        flags.append("replay")
    return dict(flags=flags,tests=rows["tests"]["tests"],calibration=v,
                example=rows["11"]["example"],worst=max(r["error"] for r in a),
                clocks=len(a),reachable=sum(r["attack"]==4 for r in a))


if __name__=="__main__":
    submit("twinroute",PARTS,["forecast.md","sectors.md","silent.md","route.py","spin.py",
           "test_route.py","../photons/pixels.py","../feedback/echo.py","../feedback/test_echo.py"],
           evaluate,review)
