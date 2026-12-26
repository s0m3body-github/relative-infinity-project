"""Reconstruct local binding, signed derivatives, receiver fringes and switch bounds."""
from math import pi
from .binding import _signed
from .bound import require
from .receiver import advance, derivative, ratio

TAGS = ("left", "mid", "right")


def check(x, y, tol=1e-8):
    require(abs(x-y) < tol, "binding or clock comparison")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def minimax(rows, mode):
    def center(text):
        return float(text.strip("[]").split()[0])

    cert, fit = rows["cert-"+mode], rows["fit-"+mode]
    dual = list(map(center, cert["dual"]))
    weights = list(map(center, cert["weights"]))
    matrix = fit["rows"]
    for row, enclosure in zip(matrix, cert["rows"], strict=True):
        for x, y in zip(row, enclosure, strict=True):
            check(x, center(y))
    selected = [matrix[i] for i in cert["support"]]
    require(len(dual) == len(weights)+1 and len(matrix) == 6, "support")
    norm = sum(map(abs, dual))
    require(norm > 0, "vanishing dual")
    for col in zip(*selected, strict=True):
        check(dot(col, dual)/norm, 0)
    value = abs(sum(dual))/norm
    check(value, max(abs(1-dot(row, weights)) for row in matrix), 1e-7)
    check(value, fit["value"], 1e-7)
    require(0 < cert["lower"] <= value <= cert["upper"] < cert["lower"]+1e-8, "gap")
    return value


def contact(data):
    rows = data["results"]
    bounds = {k: minimax(rows, k) for k in ("free", "induced")}
    require(.019 < bounds["free"] < .020 and .085 < bounds["induced"] < .086, "signed fit")
    for n in (1, 2, 3):
        model = rows[f"stability-{n}"]
        require(0 < model["g"] < 1 and model["direct"]["pole"] < model["mass"] < .4,
                "neutral pole")
        margins = model["margins"]
        require(margins[0] > margins[1] > 0 and margins[-3] > 0 > margins[-1], "stability")
        check(margins[-2], 0)
        check(margins[-1], -.01)
        for x in model["scaled"]:
            check(x, -4*(1-model["g"])/model["g"])
        for tag in (*TAGS, "old", "zero"):
            for mode, group in rows[f"{tag}-{n}"]["groups"].items():
                potential = group["potential"]
                for i, shifts in enumerate(potential):
                    for j, v in enumerate(shifts):
                        check(v, potential[j][i])
                        check(v, dot(group["field"][i], group["vertex"][j]))
                        check(v, group["one_end"][i][j]+group["binding"][i][j]*group["contact"][j])
                        if mode == "induced":
                            check(group["binding"][i][j], dot(group["field"][i], model["derivative"][j]))
                    for j in range(n):
                        pair = slice(2*j, 2*j+2)
                        check(ratio(group["energies"][pair], shifts[pair]), group["ratios"][i][j],
                              1e-6)
        forward = rows[f"zero-{n}"]["groups"]["induced"]
        for i, shifts in enumerate(forward["potential"]):
            trial = rows[f"field-{n}-{i}"]
            for v, samples in zip(shifts, zip(*trial["samples"], strict=True), strict=True):
                _, a, b, d, e = samples
                check((8*(e-d)-(b-a))/(12e-6), v, 1e-6)
                require(v < 0, "lost attraction")
            require(min(forward["binding"][i]) > 0, "lost contact response")
    return dict(**bounds, ratios=rows["zero-2"]["groups"]["induced"]["ratios"][0])


def components(data, previous):
    rows, audit = data["results"], data["audit"]["comparison"]
    for tag in TAGS:
        for n in (96, 144):
            grid = rows[tag]["grids"][f"{n}-4"]
            values = audit[tag][str(n)]["values"]
            for key in ("time", "strain", "frozen", "bare"):
                pair = [rows[f"{key}-{tag}-{n}-{j}"] for j in (99, 101)]
                rates = [_signed(z, False, (.00025, .000125, .0000625)) for z in pair]
                gap = sum(pair[0]["flat"][k]-pair[1]["flat"][k] for k in ("even", "odd"))/2
                require(gap > 0, "inverted interval")
                check(values[key], (rates[0]-rates[1])/gap)
            prior = previous["audit"]["comparison"][tag]["updated"][str(n)]
            check(values["half"], prior["slope"])
            check(values["lapse"], values["time"]+values["half"]-values["bare"])
            check(values["lapse"]+values["strain"], values["half"], 1e-5)
            for key, x in values.items():
                sample = grid[key]
                lo, hi = sample["shifts"]
                check((hi-lo)/sample["gap"], sample["beat"])
                check(x, sample["beat"], 1e-5)
        require(abs(rows[tag]["grids"]["1536-4"]["strain"]["beat"]) < .0001, "strain")
    return audit["mid"]["144"]["values"]


def readout(data, earlier):
    rows = data["results"]
    for key, group in rows["inactive"]["controls"].items():
        for pair in group["records"]:
            for trial in pair:
                for p in trial:
                    check(p, float(key == "identity"), 1e-9)
    cases = {k: v for k, v in rows.items() if k not in ("tests", "inactive")}
    for name, row in cases.items():
        trials = row["observations"]
        require([z["eps"] for z in trials] == [0., -4e-5, 4e-5, -2e-5, 2e-5], "amplitudes")
        for z in trials:
            require(max(z["audit"]["norm"], z["audit"]["balance"]) < 1e-8, "gate work")
        gaps = [b-a for a, b in (z["masses"] for z in trials)]
        check(row["duration"]*gaps[0], pi/2)
        check(row["stationary"], 2*derivative(gaps, 4e-5))
        check(row["mean"], 2*derivative([sum(z["masses"]) for z in trials], 4e-5))
        for i, mode in enumerate(("sudden", "dressed")):
            signals = [advance(z["records"][i]) for z in trials]
            check(2*derivative(signals, 4e-5), row[mode])
        ref = row["prediction"]["beat"]
        check(ref, row["dressed"], 1e-5)
        check(row["analytic"], row["sudden"], 1e-5)
        require(abs(ref-row["sudden"]) >= 1e-5 and row["flags"] == ["sudden"], "sudden miss")
        key, tag, n, r = name.split("-")
        grid = earlier["results"][tag]["grids"][n+"-"+r]
        if key in grid:
            check(grid[key]["beat"], row["dressed"], 1e-5)
    require(len(cases) == 120, "lost detector")
    return dict(misses=len(cases), center=cases["lapse-mid-192-4"]["sudden"])


def switch(data, earlier):
    rows = {k: v for k, v in data["results"].items() if k not in ("tests", "integration")}
    require(len(rows) == 120, "missing ramp")
    envelopes = []
    for key, row in rows.items():
        previous = earlier["results"][key]
        check(row["earlier"], previous["analytic"])
        check(row["bias"]+previous["prediction"]["beat"], row["earlier"], 1e-7)
        check(row["duration"], previous["duration"], 1e-5)
        check(row["bound"], 8*sum(row["weights"])/pi)
        for law in ("linear", "cosine"):
            for item, duration in zip(row[law], (.25, 1., 4., 16.), strict=True):
                check(item["ramp"], duration*row["duration"])
                require(abs(item["bias"]) <= item["bound"]+1e-12, "invalid waiting estimate")
        # A looser independent bound uses only total mode weights and the
        # minimum frequency in each branch, without the individual phases.
        cutoff = min(row["min_frequency"])*row["cosine"][-1]["ramp"]
        require(cutoff > pi, "outside the decreasing envelope")
        envelopes.append(row["bound"]*pi**2/(cutoff**2-pi**2))
        require(row["cosine"][-1]["bound"] <= envelopes[-1]+1e-12, "cosine tail")
    for label in ("linear", "cosine"):
        for i, record in enumerate(data["audit"][label]):
            values = [z[label][i]["bound"] for z in rows.values()]
            check(max(values), record["largest"], 1e-12)
            require(sum(v >= 1e-5 for v in values) == record["missed"], "ramp misses")
    require(max(envelopes) < 1e-5, "phase-independent bound")
    return dict(samples=len(rows), envelope=max(envelopes))
