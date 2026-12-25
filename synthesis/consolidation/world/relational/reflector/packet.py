"""Tests against original oscillator readings, without using the count solver."""
from fractions import Fraction as Q
import json
from math import hypot, sqrt

from simulator import reflector as r, relational as old
from .batch import HERE, run, tests

CASES = {f"mass{m}-e{j}": (m, j) for m in (1, 3) for j in (6, 4, 3, 2)}
ARCHIVE = HERE.parent/"exchange-results.json"
FILES = [ARCHIVE, HERE/"protocol.md", HERE/"protocol-push.json", "simulator/reflector.py",
         "simulator/test_reflector.py", "simulator/relational.py", "simulator/world.py"]


def direction():
    data = tests("simulator.test_reflector", "simulator.test_relational")
    trials = []
    for mass in (1., 3.):
        for q in (.01, .001, .0001, .000001):
            states = [old.absorb(mass, -sign*q, sign, q) for sign in (-1, 1)]
            erased = sum(1 == -sign for sign in (-1, 1))
            tagged = sum(abs(z.emit(-sign)/q-1) < 1.e-9 for sign,z in zip((-1,1),states))
            trials.append(dict(mass=mass, q=q, scalar_equal=states[0]==states[1],
                               erased=erased, tagged=tagged))
            if states[0] != states[1] or erased != 1 or tagged != 2:
                data["flags"].append([mass,q])
    return dict(data, directions=trials)


def determinant(m, j):
    a = Q(1,10**j)
    b = a/m
    trace = 2+2*(a+b)
    x0, x, y, next_y = Q(1), Q(1), Q(1), 1+2*b
    for _ in range(8):
        if x0*next_y-x*y != 2*b:
            raise ArithmeticError("lost determinant")
        x0,x,y,next_y = x,trace*x-x0,next_y,trace*next_y-y
    return True


def archived(m, k, events):
    checks = []
    for i, z in enumerate(events):
        right = z["side"]
        mass = m if right else 1.
        p = 0. if not i else events[i-1]["p_right" if right else "p_left"]
        incoming = z["incoming"]*(hypot(mass,p)-(2*right-1)*p)/mass
        check = dict(impact=i+1, incident=incoming, gap2=z["excess"],
                     gap_error=abs(z["excess"]/(2*mass*incoming)-1))
        if i+1 < len(events):
            field, hz = ("left",old.LEFT) if right else ("right",old.RIGHT)
            d = (events[i+1][field]-(events[i-1][field] if i else 0.))/hz
            check.update(interval=d, product=incoming*d, error=abs(incoming*d/(2*k)-1))
        checks.append(check)
    return checks


def evaluate(part):
    if part == "tests":
        return direction()
    m,j = CASES[part]
    k = 10.**(-j)
    sample = json.loads(ARCHIVE.read_bytes())["results"][part]
    history = sample["history"]
    if len(history)!=16 or sample["mass"]!=m or sample["k"]!=k:
        raise ValueError("unmatched history")
    archive = archived(m,k,history)
    gaps = [len(set(v["gap2"] for v in archive[start::2])) for start in range(2)]
    checks = {"archived":max(z.get("error",0.) for z in archive),
              "local_energy":max(z["gap_error"] for z in archive)}
    saved, flags = [], []
    if gaps != [8,8]:
        flags.append("gap count")
    for tau in (0., .01, .1, .5, 1.):
        base = r.stored(k,m,0.,tau)
        target = 2+tau*sqrt(1+2*k/m)
        products = [h["incident"]*after["elapsed"] for h,after in zip(base,base[1:])]
        def check(name,x):
            checks[name]=max(checks.get(name,0.),abs(x))
        check("delay", base[1]["elapsed"]/target-1)
        check("return_energy", base[0]["out"]*(1+2*k/m)/k-1)
        check("velocity", base[0]["v_store"]*(m+k)/k-1)
        if tau == 0:
            check("extended_products", max(abs(p/(2*k)-1) for p in products))
        elif not (base[1]["elapsed"]>2+tau and products[0]>2*k):
            flags.append("unresolved moving delay")
        for b in (-.8,-.338,0.,.338,.8):
            rows = base if not b else r.stored(k,m,b,tau)
            for i,(z,ref) in enumerate(zip(rows,base,strict=True)):
                check("balance", z["balance"])
                check("proper_hold", (z["emitted_clock"]-z["clock"])/(old.RIGHT if z["side"] else old.LEFT)-tau)
                if i:
                    check("boost_interval", z["elapsed"]/ref["elapsed"]-1)
                check("boost_energy", z["incident"]/ref["incident"]-1)
                if i<len(history):
                    h = history[i]
                    check("energy_transfer", z["incident"]/archive[i]["incident"]-1)
                    if not b:
                        check("outgoing_transfer", z["out"]/h["outgoing"]-1)
                        if not tau:
                            for field, key in (("arrival","time"),("impact","position"),
                                               ("clock","right" if h["side"] else "left")):
                                check("instant", (z[field]-h[key])/max(1.,abs(h[key])))
        saved.append(dict(tau=tau, first=base[1]["elapsed"], predicted=target, outgoing=base[0]["out"],
                          products=products, intervals=[z["elapsed"] for z in base[1:]],
                          naive_residual=base[1]["elapsed"]-(2+tau)))
    flags.extend(key for key,z in checks.items() if not z < 1.e-9)
    return dict(checks=checks, gaps=gaps, archive=archive, delays=saved, flags=flags,
                determinant=determinant(m,j))


def review(rows):
    return dict(maxima={name:max(rows[part]["checks"][name] for part in CASES)
                        for name in rows["mass1-e2"]["checks"]},
                archived_products=sum("error" in h for part in CASES for h in rows[part]["archive"]),
                extra_products=len(CASES), flags=[])


if __name__ == "__main__":
    run("mirror-packets", (*CASES,"tests"), FILES, evaluate, review)
