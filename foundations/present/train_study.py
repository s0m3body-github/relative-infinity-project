"""Cross-check worldlines by launch-time quadrature and independent signal chase."""
from math import asinh, atanh, cosh, fsum, hypot, sinh, sqrt
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from simulator.present.train import Train, boost, ramp
from simulator.candidates.kinematics import compare

D = Path(__file__).parent
FILES = [*(D/f for f in ("__init__.py", "protocol.md", "plan-push.json", "test_train.py")),
         "simulator/present/__init__.py", "simulator/present/train.py",
         "simulator/candidates/kinematics.py",
         f"rip_queue/studies/present-train.json", f"rip_queue/recipes/present-train-run.json",
         f"rip_queue/recipes/present-train-score.json"]
PARTS = ["tests", "reference", "inspection", "arms",
         *("ramp"+str(i) for i in range(32)), *("gentle"+str(i) for i in range(6))]


def integrate(a, dt, n=4096):
    # The momentum per unit mass is a*t in the inertial launch chart.
    h = dt/n
    proper, position = [], []
    for i in range(n+1):
        p = a*i*h
        weight = (1 if i in (0, n) else 4 if i % 2 else 2)/hypot(1, p)
        proper.append(weight)
        position.append(weight*p)
    return h*fsum(proper)/3, h*fsum(position)/3


def motion(i):
    v = (-.98, -.8, -.6, -.05, 0., .05, .6, .98)[i % 8]
    d = (.25, 1., 2., 4.)[i//8]
    k = d*4
    u = Train(v, d, duration=k)
    f = sqrt(1-v*v)
    eta = atanh(v)
    errors = []
    for key in ("A", "B", "rigid"):
        speed = -v if key == "B" else v
        clocks = [u.motion(key, s) for s in (-1, 0, 1)]
        for s, clock in zip((-1, 0, 1), clocks):
            a = atanh(speed)/clock.proper
            dt = clock.end.time-clock.start.time
            proper, position = integrate(a, dt)
            impact = boost(u.point(s, "hit"), speed) if s else None
            errors.extend([proper-clock.proper, position+clock.start.x-clock.end.x,
                           clock.start.time-clocks[0].start.time])
            if s:
                errors.append(proper+(impact.time-clock.end.time)*f-u.record(s)[key])
        if key != "rigid":
            for j in range(129):
                t = clocks[0].start.time+j*(clocks[0].end.time-clocks[0].start.time)/128
                errors.extend(c.reading(t)-clocks[0].reading(t) for c in clocks)
    for s in (-1, 1):
        arrival = f*d/(2*(1-s*v))
        errors.extend([arrival-boost(u.point(s, "hit"), v).time,
                       arrival*f-u.record(s)["direct"],
                       arrival+f*d/(2*(1+s*v))-d/f])
    result = u.compare()
    expected = dict(A=v*d, B=-v*d, direct=v*d, beat=2*v*d, rigid=eta*d, reset=0.)
    errors.extend(result[key]-value for key, value in expected.items())
    err = max(map(abs, errors))/max(1., d, k)
    return dict(speed=v, length=d, error=err, stamps=result,
                flags=["worldlines"] if err > 1e-8 else [])


def gentle(i):
    # Seconds for this block. Avoid subtracting multi-year absolute displays.
    v = .6 if i < 3 else -.6
    g = 10.**(-2*(i % 3))
    a = g*9.80665/299792458.
    eta = atanh(v)
    d = 1.e-6
    rear = abs(eta)/a
    # In Rindler coordinates front acceleration is a/(1+signed_a*d).
    # At common P time subtract its extra launch duration times the coasting rate.
    p = v/sqrt(1-v*v)
    elapsed = d*asinh(p)
    coast = -d*p/hypot(1, p)
    ns = 1e9*fsum((elapsed, coast))
    return dict(speed=v, rear_g=g, rear_Julian_years=rear/31557600, residual_ns=ns,
                fractional_duration_difference=elapsed/rear,
                flags=["rigid"] if abs(ns-1000*(eta-v)) > 1e-9 else [])


def evaluate(part):
    u = Train()
    if part == "tests":
        return tests(__package__+".test_train")
    if part == "arms":
        rows = compare()
        return dict(rows=rows, flags=[] if len(rows) == 7 else ["old crossing"])
    if part == "reference":
        return dict(frames=[u.chart(v) for v in (.6, 0, -.6)],
                    impact=[u.record(s) for s in (-1, 1)], speed_b=u.initial_b_speed,
                    slices={k: u.slice_difference(k, .6) for k in u.phases(0)}, flags=[])
    if part == "inspection":
        ts = (0., .25, 1., 1.25, 1.5625)
        rows = [u.inspect_all_physical_states_now(t) for t in ts]
        ok = all(abs(x-.8*t)<1e-13 for t, r in zip(ts, rows) for x in r["clocks"]["direct"])
        ok &= all("comparison" not in r["centre"] for r in rows[:-1])
        ok &= rows[-1]["centre"]["comparison"] == u.compare()
        ok &= not rows[-1]["flying"] and len(rows[0]["flying"]) == 2
        return dict(times=ts, snapshots=rows, flags=[] if ok else ["inspection"])
    return gentle(int(part[6:])) if part.startswith("gentle") else motion(int(part[4:]))


def review(rows):
    return dict(tests=rows["tests"]["tests"],
                worst=max(r.get("error", 0) for r in rows.values()),
                beat=rows["reference"]["frames"][0]["payload"]["beat"],
                gentle=[rows["gentle"+str(i)]["residual_ns"] for i in range(6)], flags=[])


if __name__ == "__main__":
    run("present-train", PARTS, FILES, evaluate, review)
