"""Reconstruct the physical comparisons from saved shell, energy and bit records."""
from .bound import require
from .collective import check, dot


def carrier(data):
    floors = []
    for r in data["results"].values():
        if "radiation" not in r:
            continue
        check(r["spring"], r["mass"]*r["root"]**2+r["real"])
        check(r["margin"], r["spring"]-r["equilibrium"])
        require(r["margin"] > 0, "unstable mode")
        check(r["static"][1], 2*r["static"][0])
        check(r["static"][2], 0.)
        rad = r["radiation"]
        for arm in rad.values():
            check(sum(s["flux"]*s["first"]**2 for s in arm["channels"]), arm["power"], 1e-14)
            for s in arm["channels"]:
                check(s["first"], s["derivative"][0])
                check(s["second"], s["derivative"][1])
        center = rad["center"]["power"]
        check(center, r["root"]*r["imag"]/2, 1e-14)
        require(min(rad[x]["power"] for x in ("lower", "upper")) > 0, "lost detuning")
        channels = rad["double"]["channels"]
        alpha = r["harmonic"]["alpha"]
        residual = [alpha*s["first"]+s["second"]/4 for s in channels]
        check(dot(residual, [s["first"]*s["flux"] for s in channels]), 0., 1e-14)
        power = dot([x*x for x in residual], [s["flux"] for s in channels])
        check(power, r["harmonic"]["floor"], 1e-14)
        if r["a"] == 8:
            require(center < 1e-22 and power > 1e-10, "lost carrier or harmonic leak")
            floors.append(power)
        if r["a"] == 6 and r["variant"] == "free":
            require(center > 1e-12, "lost lower threshold")
        if r["a"] == 12 and r["variant"] == "shared":
            require(power < 1e-20, "single control")
    return dict(floor=min(floors), maximum=max(floors))


def recoil(data, parent):
    leaks, loss, applied = [], [], []
    for r in data["results"].values():
        if "ledger" not in r:
            continue
        check(r["initial"], 5e-5, 1e-14)
        drift = 0.
        for point in r["ledger"]:
            energy = sum(point[k] for k in ("kinetic", "field", "spring", "interaction", "stencil"))
            check(energy, point["stored"], 1e-13)
            check(energy-point["missing"], r["start"], 5e-13)
            drift = max(drift, abs(point["stored"]-r["start"])/r["start"])
        check(drift, r["defect"], 1e-10)
        if r["mode"] == "oneway":
            require(drift > 1e-8, "lost recoil cost")
            loss.append(drift)
        else:
            require(drift < 1e-8, "mechanical energy")
        if r["mode"] == "prepared" and r["n"] == 32:
            check(r["exterior"]/r["interior"], r["leak"], 1e-12)
            require(r["leak"] < .001 and r["sine_error"] < .01, "no trapped wave")
            leaks.append(r["leak"])
        if r["mode"] == "kick" and r["n"] == 32:
            require(r["precursor"] < 1e-6 and r["exterior"] > .001, "causal pulse")
            applied.append(r["fraction"])
        source = parent["results"][f'{r["kind"]}-{r["variant"]}-2-{r["held"]}-768']
        for window in r["windows"]:
            for a in window["readings"]:
                for weights, beat in zip(source["coefficients"], a["beat"], strict=True):
                    check(dot(weights, a["u"])*64/(a["radius"]*r["amplitude"]), beat, 1e-7)
    return dict(leak=max(leaks), kick=min(applied), deleted=max(loss))


def flow(data):
    ratios = []
    for row in data["results"].values():
        if "spread" not in row:
            continue
        require(row["total"] > row["bare"] and row["adverse"] < 0, "wrong inertia branch")
        check(row["spring"], row["root"]**2*row["total"]+row["load"])
        check(row["colocated"], 0., 1e-14)
        check(row["limit"], row["rigid"], 1e-7)
        require(abs(row["spread"]) > 1e-9 and 0 < row["speed"] < 1., "energy placement")
        ratios.append(row["total"]/row["bare"])
        for t in row["trials"]:
            check(t["energy_wave"], row["spread"], 1e-10)
            check(t["energy"], (row["total"]+row["norm"])*(t["amplitude"]*row["root"])**2/2, 1e-12)
            require(min(t["margin"], t["passive"]) > 0 and t["speed"] < 1, "inadmissible density")
            require(max(t["joint"], t["drift"], abs(t["first"]), abs(t["second"])) < 1e-10
                    and t["residual"] > 1e-10, "lost amplitude test")
    return dict(inertia=max(ratios))


def phase(record):
    base, tangent = record
    check(base[0]+base[2], 1.)
    check(base[1]+base[3], 1.)
    check(tangent[0]+tangent[2], 0.)
    check(tangent[1]+tangent[3], 0.)
    z = complex(base[0]-base[2], base[1]-base[3])
    dz = complex(tangent[0]-tangent[2], tangent[1]-tangent[3])
    require(.9 < abs(z) <= 1+1e-10, "missing fringe")
    return (dz/z).imag


def analyzer(reading, gap):
    v = reading["values"]
    for gate in ("ordinary", "matched", "transferred"):
        data = reading["records"][gate]
        for j, (a, b) in enumerate(((0, 2), (0, 64), (47, 111))):
            check((phase(data[str(a)])-phase(data[str(b)]))/(gap*(b-a)), v[gate][j])
    errors = {gate: max(abs(a-b) for a, b in zip(values, v["diagonal"], strict=True))
              for gate, values in v.items()}
    require(errors["matched"] < 1e-5, "rotation did not isolate the ground poles")
    return errors


def fringe(data):
    readings = []
    for r in data["results"].values():
        if "poles" not in r:
            continue
        low, high = r["poles"]
        gap = high["mass"]-low["mass"]
        require(gap > 0 and max(high["derivative"], low["derivative"]) < 1e-6, "pole test")
        if r["mode"] == "control":
            for name, rec in r["samples"].items():
                error = analyzer(rec, gap)
                if name == "multiplier":
                    require(max(error.values()) < 1e-5, "excitation from a pure multiplier")
        else:
            for field in r["fields"]:
                check(field["gap"], gap)
                error = analyzer(field["results"]["8"], gap)
                for gate in ("ordinary", "matched", "transferred"):
                    check(field[gate], error[gate])
                if r["grid"] == "fine":
                    readings.append(error)
    worst = {k: max(t[k] for t in readings) for k in ("matched", "ordinary", "transferred")}
    require(min(worst["ordinary"], worst["transferred"]) > 1e-5, "lost transfer failure")
    return worst


def resolution(data):
    rows = data["results"]
    for rec in rows.values():
        if "cases" not in rec:
            continue
        require(len(rec["cases"]) == 8, "missing drive")
        for group in rec["cases"].values():
            for sample in group:
                check(sample["gap"], rec["gap"])
                analyzer(sample["results"]["8"], rec["gap"])
        for reading in rec["controls"].values():
            analyzer(reading, rec["gap"])
    for label in ("8", "exact"):
        signs = []
        for n in (576, 768, 1152, 1536):
            row = rows[f"local-2-{n}"]["cases"]["local-shared-1-prepared-32"][0]
            result = row["results"][label]["values"]
            signs.append([result[k][-1] for k in ("ordinary", "matched")])
        require(signs == data["audit"]["selected"][label], "changed sign series")
        require(signs[-1][0] > .01 and signs[-1][1] < -.01 and
                max(abs(a-b) for a, b in zip(signs[-1], signs[-2])) < .001, "opposite readings")
    return dict(observed=data["audit"]["selected"]["8"][-1], sinusoid=signs[-1])
