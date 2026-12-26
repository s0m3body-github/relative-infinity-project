"""Rebuild exchange ratios, propagation and detector comparisons from saved records."""
from math import atan2, ceil, log, log1p, pi, sin, sqrt
from .bound import require
from .collective import check, dot


def ratio(m, p, source, level, t):
    terms = [1., t, t*t]
    a, b = [dot(p[source][i], terms) for i in (level, level+1)]
    return (b-a)/(m[level+1]-m[level])*(m[level+1]+m[level])/(a+b)


def odd(data):
    rows = data["results"]
    for row in rows.values():
        if "masses" not in row:
            continue
        m = row["masses"]
        indices = [(i, j) for i in range(len(m)) for j in range(0, len(m), 2)]
        for trial in row["results"].values():
            p = trial["coefficients"]
            for i, vector in enumerate(p):
                for j, coefficients in enumerate(vector):
                    for k, x in enumerate(coefficients):
                        check(x, p[j][i][k])
            quadratic = max(abs((p[i][j+1][2]-p[i][j][2])/(m[j+1]-m[j])/m[i]) for i, j in indices)

            def error(t):
                return max(abs(ratio(m, p, i, j, t)-1) for i, j in indices)

            for sample in trial["samples"].values():
                t = sample["t"]
                check(error(t), sample["ratio"], 1e-6)
                check(t*t*quadratic, sample["quadratic"], 1e-6)
                i, j = sample["worst"]
                check(ratio(m, p, i, j*2, t), sample["value"], 1e-6)
            edge = trial["radius"]
            require(0 <= edge <= 1, "invalid radius")
            if edge == 0:
                require(error(0) >= .01-1e-6, "lost origin")
            elif edge < 1:
                check(max(error(-edge), error(edge)), .01, 1e-6)
            else:
                require(max(error(-1), error(1)) <= .01+1e-6, "lost boundary")
    for kind in ("local", "internal"):
        prefix = kind+"-3-"
        for label, lo, hi in (("tenth", 9, 11), ("root", .9, 1.1), ("eta", .09, .11)):
            a, b = [rows[prefix+tag+"-fine"]["results"]["30-8"]["samples"][label]["quadratic"]
                    for tag in ("tiny", "small")]
            require(lo < a/b < hi, "lost conversion scaling")
    near = rows["internal-3-base-fine"]["results"]["10-2"]
    require(near["samples"]["eta"]["ratio"] > .01, "lost close failure")
    return dict(near=near["radius"], remap=data["audit"]["remap"])


def plane(data):
    rows = data["results"]
    for row in rows.values():
        if "work" not in row:
            continue
        check(row["energy"], row["work"])
        check(row["flux"], row["work"])
        check(row["flux"], sum(o["flux"] for o in row["outputs"]))
        check(row["old_flux"], sum(o["old"] for o in row["outputs"]))
        require(row["before"] < 1e-12 and row["characteristic"] < 1e-9, "wrong waveform")
        require(row["continuum"] <= row["bound"] and (row["pitch"] < 32 or row["bound"] < .01),
                "pulse accuracy")
        for o in row["outputs"]:
            check(o["old"]-o["correction"], o["flux"])
            if row["kind"] == "broken":
                require(o["flux"] < 0 and row["constraint"] > .01, "lost negative energy")
            else:
                check(o["tt"], o["flux"])
                require(row["constraint"] < 1e-8 and o["mismatch"] < 1e-8, "constraint")
        check(row["flux"], rows[f'{row["kind"]}-0-{row["pitch"]}']["flux"])
        if row["kind"] in ("trace", "long"):
            check(row["flux"], 0.)
        if row["kind"] in ("mixed", "tensor"):
            require(row["flux"] > 0 and row["old_flux"]-row["flux"] > .01, "lost original error")
    mixed = rows["mixed-0-32"]
    for column in ("no_current", "cube"):
        require(abs(sum(o[column] for o in mixed["outputs"])-mixed["flux"]) > .01, "lost axis control")
    check(data["audit"]["discrepancy"], 0., 1e-10)
    return dict(mixed=mixed["flux"], broken=rows["broken-0-32"]["flux"], old=mixed["old_flux"])


def angle(bit):
    a, b, c, d = bit
    check(a+c, 1.)
    check(b+d, 1.)
    check((a-c)**2+(b-d)**2, 1.)
    return atan2(b-d, a-c)


def arrival(data):
    rows = data["results"]
    blank = rows["blank"]["records"]
    require(blank["active"] == blank["repeat"] and
            blank["active"]["bit"][0] == blank["opposite"]["bit"][0], "record control")
    for gate in ("blocked", "identity"):
        require(max(blank[gate]["bit"])-min(blank[gate]["bit"]) < 1e-12, "spurious contrast")
    maxima = {}
    for row in rows.values():
        if "windows" not in row:
            continue
        for energy in row["work"]:
            check(energy["excess"], energy["static"]+energy["parameter"])
            require(abs(energy["spectral"]-energy["excess"]) <= energy["tail"]+1e-10 and
                    -1e-10 <= energy["excess"] <= energy["bound"]+1e-10, "source energy")
        for key, window in row["windows"].items():
            for j, pair in enumerate(window["pairs"]):
                w = row["coefficients"][j]
                check(dot(w, row["static"]), row["target"][j])
                check(dot(list(map(abs, w)), row["limits"]), row["envelope"][j])
                check(dot(w, window["modes"]), pair["exact"], 1e-7)
                base = pair["gap"]*window["length"]
                flat = angle(pair["flat"])
                check(flat, base)
                for k, out in enumerate(pair["pulses"]):
                    phase = flat-angle(out["bit"])
                    beat = phase*30/(base*row["gain"]*row["mass"])*2**k
                    check(beat, pair["beat"][k], 1e-6)
                    check(beat, pair["exact"], 1e-6)
                    require(max(out["balance"], out["number"]) < 1e-10, "mixer work")
                if key == "prior":
                    check(pair["exact"], 0.)
                if key in ("late", "later"):
                    error = abs(pair["beat"][0]-row["target"][j])
                    check(error, pair["error"])
                    require(error < row["envelope"][j]+1e-7, "outside energy bound")
                    if row["order"] == 768:
                        case = row["variant"], row["tau"]
                        maxima[case] = max(error, maxima.get(case, 0.))
                        if row["variant"] == "shared":
                            require(row["envelope"][j] < .01, "lost shared bound")
    for (name, tau), value in maxima.items():
        check(value, data["audit"]["comparison"][name][str(tau)]["maximum"])
    require(maxima["free", 2] > 10 and maxima["free", 128] < .01, "switch controls")
    return dict(fast=maxima["free", 2], slow=maxima["free", 128], shared=maxima["shared", 2])


def wait(data, parent):
    rows = data["results"]
    counts = dict(free=0, shared=0, aligned=0)
    residual = 0.
    for name, row in rows.items():
        if row.get("cutoff") != 32:
            continue
        source = parent["results"][row["case"]]
        for j, p in enumerate(row["pairs"]):
            series = p["series"]
            second = rows[name[:-2]+"16"]["pairs"][j]["series"]
            require(len(series) == len(second) == 513, "incomplete grid")
            residual = max(residual, max(abs(a-b) for a, b in zip(series, second)))
            index = max(range(513), key=lambda k: abs(series[k]))
            check(index/4, p["delay"])
            check(series[index], p["value"])
            check(p["value"], p["direct"], 1e-6)
            for k, early in enumerate(("late", "later")):
                prior = source["windows"][early]["pairs"][j]
                check(series[256*k], prior["beat"][0]-source["target"][j], 1e-6)
            misses = sum(abs(x) >= .01 for x in series)
            require(misses == p["misses"], "missed delay")
            counts[row["variant"]] += misses
            if row["variant"] == "shared":
                for label in ("fixed", "1", "100", "1000"):
                    c = p["costs"][label]
                    duration = 64 if label == "fixed" else 2*pi*int(label)/prior["gap"]
                    delta = .01*duration*prior["gap"]*source["mass"]*source["gain"]/30
                    check(duration, c["duration"])
                    check(delta, c["delta"], 1e-15)
                    check(c["epsilon"], sin(delta/2)/sqrt(8), 1e-15)
                    lower = ceil(log(.19)/log1p(-sin(2.1*c["delta"]/2)**2))
                    check(lower, c["necessary"], 1e-13)
                    check(8*ceil(log(320)/(2*c["epsilon"]**2)), c["sufficient"], 1e-13)
                    check(duration*c["sufficient"], c["exposure"])
                    require(c["necessary"] < c["sufficient"] and c["branch"] < pi and
                            c["envelope"] < .01, "sampling conditions")
    require(residual < 1e-6 and counts["free"] and not counts["aligned"] and not counts["shared"],
            "delay controls")
    check(residual, data["audit"]["residual"])
    for key in counts:
        require(counts[key] == data["audit"]["comparison"][key]["misses"], "wrong total")
    return dict(**counts, residual=residual)
