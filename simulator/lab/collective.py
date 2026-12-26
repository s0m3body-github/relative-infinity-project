"""Recover scalar and directional comparisons from the recorded spectra and sources."""
from math import isclose
from .bound import require
from .receiver import ratio


def check(x, y, tol=1e-8):
    require(isclose(x, y, rel_tol=tol, abs_tol=tol), "inconsistent scale record")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def slopes(row):
    h = row["h"] if "h" in row else row["step"]
    return [(8*(e-d)-(b-a))/(6*h) for a, b, d, e in zip(*row["samples"], strict=True)]


def relative(masses, shifts):
    return [ratio(masses[i:i+2], shifts[i:i+2]) for i in range(0, len(masses), 2)]


def internal(data):
    rows = data["results"]
    for n in (1, 2, 3):
        for key in ("medium", "fine", "wide", "coarse"):
            row = rows[f"rest-{n}-{key}"]
            require(row["kernel_log_leg_max"] < 0 and row["margin"] > 0, "wrong branch")
            for m, q in zip(row["masses"], row["charges"], strict=True):
                check(sum(q), m, 1e-6)
            for i, pot in enumerate(row["potential"]):
                require(max(pot) < 0, "repulsive control")
                for x, y in zip(relative(row["masses"], pot), row["ratios"][i], strict=True):
                    check(x, y)
                    require(x < 0, "lost original sign")
            for case in ("slow", "fast"):
                sample = rows[f"{case}-{n}-{key}"]
                for name, result in sample["rows"].items():
                    for m, energy, err in zip(result["rest"], result["moving"], result["error"], strict=True):
                        check(energy-err, (m*m+sample["total"]**2)**.5, 1e-11)
                    if name == "local":
                        require(max(map(abs, result["error"])) < 1e-7, "lost local control")
                    else:
                        require(max(map(abs, result["error"])) > 1e-8, "lost dispersion discrepancy")
        for i in range(2*n):
            for trial in rows[f"perturb-{n}-{i}"]["trials"]:
                for s, q in zip(slopes(trial), rows[f"rest-{n}-medium"]["charges"], strict=True):
                    check(s, dot(q, trial["direction"]), 1e-6)
    return dict(forward=rows["rest-2-fine"]["ratios"][0], catalogues=3)


def distance(m, row, energy, force):
    spread = 0.
    mismatch = 0.
    for i, values in enumerate(row[energy]):
        for j, v in enumerate(values):
            check(v, row[energy][j][i], 1e-10)
            check(row[force][i][j], row[force][j][i], 1e-10)
            mismatch = max(mismatch, abs(row[force][i][j]/(m[i]*m[j])-1))
        if row.get("resolved", True):
            spread = max(spread, max(abs(t-1) for t in relative(m, values)))
    check(mismatch, row["force_error" if force == "force" else "force"])
    if row.get("resolved", True):
        check(spread, row["ratio_error" if force == "force" else "ratio"])
    return spread


def medium(data, internal_data):
    rows, spectra = data["results"], 0
    for kind in ("local", "internal"):
        for n in (1, 2, 3):
            prefix = f"{kind}-{n}-"
            m = internal_data["results"][f"{'local' if kind == 'local' else 'rest'}-{n}-fine"]["masses"]
            for name in ("locked", "unequal", "cut", "pin", "frozen"):
                row = rows[prefix+name]
                expected = {"pin": 0, "cut": 3 if n == 1 else 2}.get(name, 1)
                require(row["gaps"].count(0.) == expected == row["nullity"] == row["free_components"],
                        "changes the number of free scales")
                maximum = max(abs(v-1) for r in row["residue"] for v in r)
                check(maximum, row["pole_error"])
                require((maximum < .01) == (name in ("locked", "unequal")), "wrong residue")
                for sample in (*row["samples"].values(), *row["shells"].values()):
                    distance(m, sample, "potential", "force")
                spectra += 1
            for i in range(2*n):
                for record in rows[prefix+f"source{i}"]["cases"]:
                    key = f'{record["radius"]}-{record["size"]}'
                    expected = rows[prefix+"locked"]["shells"][key]["potential"][i]
                    for x, y in zip(slopes(record), expected, strict=True):
                        check(x, -y, 1e-6)
    return dict(spectra=spectra, shell=rows["internal-3-locked"]["shells"]["30-8"]["ratio_error"])


def direction(data):
    rows, count = data["results"], 0
    for k in ("icosa", "cube"):
        require(rows["axes"][k]["rank"] == (6 if k == "icosa" else 3), "stress rank")
    left, right = rows["ambiguity"]["null"]
    for a, b in zip(left, right, strict=True):
        check(a, b)
    for x, y in zip(rows["ambiguity"]["rest"], (4, 6), strict=True):
        check(x, y)
    for optical in rows["optical"]["observations"]:
        for s, sample in enumerate(optical["rows"]):
            residual = s-1-float(optical["case"]["gamma"])
            check(residual, sample["residual"])
            check(residual/float(optical["case"]["quoted_error"]), sample["sigma"])
            require(sample["passes"] == (s == 2), "optical exclusion")
    for row in rows.values():
        if "momenta" not in row:
            continue
        def product(a, b):
            return a[0]*b[0]-dot(a[1:], b[1:])
        for i, j, x, y in row["values"]:
            a, b = row["momenta"][i], row["momenta"][j]
            check(x, y, 1e-10)
            check(x*a[0]*b[0], 2*product(a, b)**2-product(a, a)*product(b, b), 1e-10)
            count += 1
        require(min(*row["scalar"], row["cube"], row["no_current"]) > .01, "adverse motion")
    return dict(pairs=count, optics=len(rows["optical"]["observations"]))


def doublet(data):
    rows, worst = data["results"], 0.
    for row in rows.values():
        if "variants" not in row:
            continue
        m = row["masses"]
        for tag, variant in row["variants"].items():
            for geometry in ("10-2", "30-8", "100-8"):
                sample = variant["samples"][geometry]
                spread = distance(m, sample, "energy", "radial")
                if tag == "both" and geometry == "30-8":
                    worst = max(worst, spread)
        for i, trial in enumerate(row["replay"]):
            energy = row["variants"]["both"]["samples"]["30-8"]["energy"][i]
            for x, y in zip(relative(m, slopes(trial)), relative(m, energy), strict=True):
                check(x, y, .001)
    for kind in ("local", "internal"):
        def beat(tag):
            return rows[f"{kind}-3-{tag}-fine"]["variants"]["free"]["samples"]["30-8"]["beat"]
        require(9 < beat("tiny")/beat("small") < 11, "lost inverse gap")
    return dict(shared=worst, variants=4)
