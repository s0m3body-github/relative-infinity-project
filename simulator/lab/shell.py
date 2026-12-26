"""Reconstruct local launch work, two-copy records and the mechanical comparison."""
from math import log, sqrt
from .bound import require
from .collective import check, dot

WINDOWS = ((0, 2), (0, 64), (47, 64))


def trials(data):
    return {k: v for k, v in data["results"].items() if k not in ("tests", "control")}


def energy(row):
    check(row["positive"]-row["returned"], row["work"], 1e-14)
    require(min(row["ledger"]) > 0 and row["defect"] < 1e-8, "field work")
    for value in row["ledger"]:
        check(value, row["work"], 1e-12)
    check(row["interior"]*row["leak"], row["exterior"], 1e-13)


def chain(data):
    leak = []
    for r in trials(data).values():
        check(r["inertia"], (13/6)/(1+sqrt(1-.78**2)))
        require(0 < r["floor"] <= min(r["springs"]) and r["bound"] < 4, "restoring force")
        require(max(r["number"], r["symmetry"], r["residual"]["profile"]) < 1e-8, "carrier")
        require(min(r["residual"][k] for k in ("uniform", "detuned")) > 1e-9, "lost controls")
        for t in r["results"].values():
            energy(t)
            check(t["work"], 5e-5, 1e-14)
        a, b, d = (r["results"][k]["leak"] for k in ("profile", "uniform", "detuned"))
        require(a < min(b, 1e-6) and d > .01, "spring substitution")
        leak.append(a)
    return dict(leak=max(leak))


def pump(data):
    rows = trials(data)
    for k, r in rows.items():
        energy(r)
        check(r["work"], 5e-5, 1e-14)
        check(r["fraction"], r["projection"][0], 1e-13)
        require(0 < r["fraction"] <= 1+1e-10 and r["precursor"] < 1e-12, "initial history")
        for v in r["projection"]:
            check(v, r["fraction"])
        if k.endswith("-layer-16-32"):
            old = rows[k.replace("-16-32", "-0-32")]
            require(old["fraction"] < r["fraction"] and old["pulse"] > r["pulse"], "launch")
    loaded = [r for k, r in rows.items() if k.endswith("-patch-16-32")]
    return dict(minimum=min(r["fraction"] for r in loaded), pulse=max(r["pulse"] for r in loaded))


def uniform(data, first):
    rows = trials(data)
    for k, r in rows.items():
        check(max(r["profile"])-min(r["profile"]), r["spread"], 1e-12)
        require(r["floor"] > 0 > r["unsupported"] and min(r["profile"]) > 0, "missing negative direction")
        require(abs(r["shift"]) > 1e-10 and r["spread"] > 1e-9, "lost profile")
        require((r["residual"] > 1e-5) if first else (r["residual"] < 1e-8), "cell weight")
        require((r["own"]["leak"] > 1e-8) == first, "changed launch failure")
        check(r["pin"], rows["local-shared-0-"+str(r["n"])]["kappa"])
        for t in (r["own"], r["fixed"]):
            energy(t)
    return dict(residual=max(r["residual"] for r in rows.values()),
                transferred=max(r["fixed"]["leak"] for r in rows.values()))


def reading(r, gap):
    phases = {}
    for key, (base, slopes) in r["records"]["joint"].items():
        for p, expected in zip(base, (1., .75, .5, .75), strict=True):
            check(p, expected, 1e-11)
        check(slopes[1], -slopes[3], 1e-10)
        check(slopes[0], 0., 1e-10)
        check(slopes[2], 0., 1e-10)
        phases[int(key)] = -2*(slopes[1]-slopes[3])
        d = r["dark"][key]
        check(d["clock"], phases[int(key)]**2/8, 1e-9)
        check(d["total"], d["clock"]+d["excitation"], 1e-9)
        require(min(d.values()) >= 0, "negative dark signal")
    for i, (t, dt) in enumerate(WINDOWS):
        v = (phases[t+dt]-phases[t])/(dt*gap)
        check(r["joint"][i], v, 1e-7)
        require(abs(v-r["diagonal"][i]) < 1e-6, "diagonal")
    require(r["charged"] is None and r["blocked"] is None, "false contrast")


def cost(signal, shots, gap, scale):
    phase = 64*gap*scale*signal["joint"][-1]
    check(shots["angle"], phase, 1e-18)
    check(shots["odd"], scale**2*signal["dark"]["111"]["total"], 1e-20)
    if phase:
        check(shots["per_setting"]*phase**2, 3.)


def copies(data):
    rows = trials(data)
    for r in rows.values():
        for w in r["work"]:
            require(w["energy"] > w["threshold"] > w["mass"], "unbinding")
        for control in r["controls"].values():
            reading(control, r["gap"])
        for x in r["controls"]["same"]["joint"]:
            check(x, 0.)
        for x in r["controls"]["multiplier"]["joint"]:
            check(x, 1., 1e-6)
        for group in r["cases"].values():
            for lab in ("flat", "far", "relative"):
                reading(group[lab], r["gap"])
            for x, y, z in zip(*(group[lab]["joint"] for lab in ("flat", "far", "relative")), strict=True):
                check(x-y, z, 1e-6)
            cost(group["relative"], group["shots"], r["gap"], group["scale"])
    v = rows["local-2-1536"]["cases"]["local-shared-1-prepared-32"]
    require(v["relative"]["joint"][-1] < -.01 < 0 < v["flat"]["neutral"][-1], "lost sign")
    return dict(signal=v["relative"]["joint"], odd=v["shots"]["odd"])


def transfer(data, first):
    rows = trials(data)
    common, difference = [], []
    for k, r in rows.items():
        s = r["source"]
        energy(s)
        if k.startswith("transfer-"):
            reference = rows[f'transfer-local-shared-0-{s["n"]}-{r["order"]}']["source"]
            # The same reference eigenproblem is solved independently on
            # three machines. Preserve integer timings and the input values
            # to 12 relative decimal places, including the small drive.
            actual, baseline = s["setting"], reference["setting"]
            require(actual["steps"] == baseline["steps"] == s["steps"] and "fraction" not in s,
                    "drive changed")
            for name in ("spring", "angle", "force"):
                check(actual[name]/baseline[name], 1., 1e-12)
            check(reference["work"], 5e-5, 1e-14)
        for v in r["readings"]:
            reading(v, v["gap"])
            cost(v, v["shots"], v["gap"], v["scale"])
            if v["dark_trials"] is not None:
                check(v["dark_trials"]*v["shots"]["odd"], log(20))
                check(v["dark_trials"]*v["pure_clock"], v["pure_count"])
            m = v["mechanical"]
            for j, p in enumerate(m["modes"]):
                check(dot(m["weights"], p), m["mean"][j])
                check(dot(m["splitting"], p), m["beat"][j])
                check(v["joint"][j], v["matched"][j], 1e-6)
                difference.append(abs(m["mean"][j]-v["joint"][j]))
            error = max(abs(a-b) for a, b in zip(v["common"], v["common_mean"], strict=True))
            check(v["common_error"], error)
            common.append(error)
    require(max(common) > .01 if first else max(common) < 1e-5, "emitter normalization")
    selected = rows["transfer-local-shared-1-32-1536"]["readings"][2]
    require(selected["joint"][-1] < 0 and max(difference) > .01, "lost contrast")
    return dict(common=max(common), maximum=max(difference), selected=selected["joint"])
