"""Replay both signed receiver experiments using only archived numbers and math."""
from math import atan2, isclose, pi
from .bound import fractions, require

SCALES = ("scale20", "scale35", "scale80")
READS = ("stationary", "sudden", "dressed")


def ratio(m, u):
    require(m[1] > m[0] and sum(u) != 0, "unresolved comparison")
    return (u[1]-u[0])*sum(m)/((m[1]-m[0])*sum(u))


def advance(pair):
    def fringe(values):
        a, b, c, d = values
        require(all(-1e-10 <= v <= 1+1e-10 for v in values), "invalid probability")
        z = complex(a-c, b-d)
        require(.95 < abs(z) < 1.00001, "receiver visibility")
        return z

    initial, final = pair
    z = fringe(final)*fringe(initial).conjugate()
    return atan2(z.imag, z.real)


def derivative(values, step):
    base, lo, hi, left, right = values
    return (8*(right-left)-(hi-lo))/(6*step*base)


def read(row):
    trials = row["trials"]
    require([t["eps"] for t in trials] == [0., -2e-5, 2e-5, -1e-5, 1e-5], "source sequence")
    for t in trials:
        audit = t["audit"]
        require(max(audit["norm"], audit["balance"]) < 1e-8 and audit["loss"] > .1,
                "switch work, norm or lost disturbance")
    mean = derivative([sum(t["masses"]) for t in trials], 2e-5)
    gaps = [b-a for a, b in (t["masses"] for t in trials)]
    require(min(gaps) > 0 and abs(row["duration"]*gaps[0]-pi/2) < 1e-10, "timing")
    require(abs(mean-row["mean"][-1]) < 1e-9, "mean mass")
    values = [gaps]+[[advance(t["records"][i]) for t in trials] for i in range(2)]
    out = {}
    for key, channel in zip(READS, values, strict=True):
        out[key] = derivative(channel, 2e-5)/mean
        require(abs(out[key]-row["ratios"][key][-1]) < 1e-7, "phase or energy changed")
    return out


def algebra(rows):
    masses = rows["source3"]["masses"]
    require(abs(2*pi/(masses[5]-masses[4])-43172.279299) < 1e-4, "period")
    levels = [fractions(m, a) for m, a in zip(masses, (.2, .2, .35, .35, .8, .8), strict=True)]
    equal = ratio(masses[-2:], [masses[i]*levels[i][0] for i in (4, 5)])
    require(abs(equal+2.7546906735) < 1e-8 and levels[4][0] > levels[5][0], "equal mass")
    errors = []
    for j in (0, 1):
        x, y, _ = zip(*levels[j::2])
        c = [x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)]
        gap = abs(sum(c))/sum(map(abs, c))
        lp = rows["quadrature"]["programs"][j]
        u, v = lp["weights"]
        actual = max(abs(1-u*a-v*b) for a, b in zip(x, y, strict=True))
        require(.0848 < gap < .0852 and max(abs(actual-gap), abs(lp["error"]-gap)) < 1e-9,
                "signed minimax")
        errors.append(gap)
    require(rows["integer"]["comparisons"] == 53 and not rows["integer"]["flags"], "integer")
    return equal, errors


def verify(data, prior):
    rows = data["results"]
    equal, errors = algebra(rows)
    require(max(rows["inactive"]["errors"].values()) < 1e-9, "inactive receiver")
    for k in (1, 2):
        archived = prior["results"][f"scan-{k}"]
        src = rows[f"source{k}"]
        m = archived["masses"]
        for i in range(len(m)):
            for j in range(len(m)):
                u = -m[i]*m[j]*archived["tuned"]["residue"][i][j]
                require(abs(u-src["U"][i][j]) < 1e-10 and
                        archived["forward"][i][j] == src["forward"][i][j] < 0, "normalization")
    targets = {"common80": equal, **dict.fromkeys(SCALES, 1.)}
    for key, cat, held, column, receivers in (
            ("tuned", 2, 0, "U", ("20", "35")), ("swap", 2, 2, "U", ("20", "35")),
            ("forward", 2, 0, "forward", ("20", "35")), ("third", 3, 0, "U", ("80",))):
        src = rows[f"source{cat}"]
        for label in receivers:
            i = 2*("20", "35", "80").index(label)
            d = ratio(src["masses"][i:i+2], src[column][held][i:i+2])
            require(d < -1, "lost sign reversal")
            targets[key+label] = d
    misses, observed = [], {}
    for key, target in targets.items():
        grids = {g: read(rows[key+"-"+g]) for g in ("short1", "short2", "long1", "long2")}
        observed[key] = grids["long2"]["sudden"]
        for mode, value in grids["long2"].items():
            require(abs(value/target-1) < .01 and abs(grids["short2"][mode]/value-1) < .005,
                    "source comparison or length")
            if abs(grids["long1"][mode]/value-1) >= .005:
                misses.append(key+"-"+mode)
    require(misses == data["audit"]["flags"] == [k+"-"+m for k in SCALES for m in READS],
            "coarse pitch misses")
    return dict(observed=observed, misses=misses, minimax=errors, equal=equal)


def refine(data, first):
    rows, old = data["results"], first["results"]
    require(first["audit"]["flags"] == data["audit"]["previous"], "missing failures")
    fine = {}
    for k in SCALES:
        earlier = read(old[k+"-long2"])
        short, long = [read(rows[k+"-"+g]) for g in ("small", "large")]
        for mode, value in long.items():
            require(abs(value-1) < .01 and
                    max(abs(r[mode]/value-1) for r in (earlier, short)) < .005, "fine grid")
        fine[k] = long["sudden"]
        samples = rows["derivative"]["series"][k]
        require(len(samples) == 15 and all(abs(t["moving"]-1) < 1e-8 for t in samples),
                "moving cutoff")
        implicit = {(t["length"], t["pitch"]): t["fixed"] for t in samples}
        require(abs(implicit[512, .25]-long["stationary"]) < 1e-5, "regulator")
    m = old["source2"]["masses"]
    crossings = []
    for key, row in rows.items():
        if not key.startswith("held-"):
            continue
        for i, match in enumerate(row["matches"]):
            d = [ratio(m[2*j:2*j+2], u) for j, u in enumerate(match["shifts"])]
            require(abs(d[i]-1) < 1e-7 and abs(d[1-i]-1) > 1 and
                    abs(d[1-i]-match["ratios"][1-i]) < 1e-6, "selective clock match")
            require(16 < match["distance"] < 32 and
                    all(x < 0 for pair in match["right"] for x in pair), "force")
        crossings.append([v["distance"] for v in row["matches"]])
        for r, pair in zip((16, 32, 64, 96), row["observations"], strict=True):
            for i, obs in enumerate(pair):
                u = obs["shifts"]
                masses = m[2*i:2*i+2]
                d = derivative([advance(v) for v in obs["measured"]], .01)*sum(masses)/sum(u)
                require(obs["distance"] == r and obs["inactive"] < 1e-9 and
                        all(x < 0 for x in obs["right"]) and (d < 0) == (r == 16) and
                        isclose(d, ratio(masses, u), rel_tol=.001), "separated reading")
    require(len(crossings) == 4 and all(max(x)-min(x) < 1e-7 for x in zip(*crossings)),
            "separation convergence")
    return dict(fine=fine, crossings=crossings[0])
