"""Fresh trials and cross-model reduction for the finite radial experiment."""
import json
from math import exp, isclose, pi
from pathlib import Path

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .material import mass, support
from .model import Model, CLOCKS, RULERS
from .rays import propagate, projection, samples, solar
from .stations import certificate, observe, perturbed

HERE = Path(__file__).parent
ORIGINAL = Path("repo/publication/clock_case")
FILES = [HERE/name for name in ("model.py", "material.py", "rays.py", "stations.py",
         "protocol.md", "forecast-push.json", "test_exterior.py")]
FILES += [ORIGINAL/name for name in ("optics.py", "tracking.py", "independent.py", "test_case.py",
          "data/messenger.txt", "data/ranges.csv", "data/sgra.csv", "data/shadow_variants.csv",
          "results/grid.json", "results/tracking.json", "results/direct.json")]
PARTS = ["tests", "reference"]+[f"{part}-{key}-{ruler}" for key in CLOCKS
                               for ruler in RULERS for part in ("station", "ray")]


def reference():
    from repo.publication.clock_case import optics, tracking, independent

    def saved(name):
        return json.loads((ORIGINAL/f"results/{name}.json").read_text())

    historic = saved("grid")
    direct = independent.compare()
    observed = tracking.analyze()
    flags = []
    if direct != saved("direct") or set(direct) != set(historic):
        flags.append("independent extrema")
    if json.loads(json.dumps(observed)) != saved("tracking"):
        flags.append("tracking")
    rows = {}
    for pair, row in historic.items():
        fresh = optics.summary(*pair.split("/"))
        for k, v in fresh.items():
            same = isclose(v, row[k], rel_tol=2e-12, abs_tol=1e-14) if isinstance(v, float) else v == row[k]
            if not same:
                flags.append(f"{pair} {k}")
        rows[pair] = dict(impact=fresh["impact"], beta=fresh["beta"], inside=fresh["inside_24"],
                          decisions=fresh["default"], rounding=direct[pair]["rounding"])
    return dict(flags=flags, rows=rows, counts=observed["counts"], rms=observed["later"],
                groups=len(observed["stations"]), affine=observed["affine"])


def station_trial(m):
    flags, cases = [], []
    for q in (.01, .2, .8, 1.2):
        for z in (1/64, 1/16):
            coarse, fine = (observe(m, q, z, n) for n in (32, 64))
            reading = fine["contrast"]
            change = abs(reading-coarse["contrast"])
            ricci = projection(m, q)
            if max(change, fine["spacing_error"], coarse["spacing_error"]) > 2e-11:
                flags.append(f"refinement {q} {z}")
            if m.clock != "checks":
                if m.ruler == "inverse":
                    lo = (1-z)*exp(q/(1-z)-q)+(1+z)*exp(q/(1+z)-q)-2
                    hi = q*q*z*z/((1+q/2)*((1-q/2)**2-z*z))
                    if not lo-2e-11 <= reading <= hi+2e-11:
                        flags.append(f"station bounds {q} {z}")
                if m.clock == "one" and m.ruler == "harmonic":
                    if abs(reading) > 2e-11 or abs(ricci) > 1e-12 or fine["equal_r"] <= 0:
                        flags.append("Schwarzschild control")
                elif reading <= 0 or ricci >= 0:
                    flags.append(f"sign {q} {z}")
            cases.append(dict(**fine, coarse=coarse["contrast"], change=change, ricci=ricci))
    return dict(flags=flags, cases=cases, errors=[perturbed(m, err) for err in (1e-6, 1e-4)],
                work=support(m), reconstructed_mass=[mass(m, x) for x in (.2, .6, 1.)])


def ray_trial(m):
    flags = []
    result = propagate(m)
    if not result["outside"] > result["inside"] == result["impact"]:
        flags.append("surface cutoff")
    if m.ruler == "inverse":
        if not result["critical_u"] < result["throat_u"]:
            flags.append("radial minimum")
        if any(abs(t["affine"]-1+1/t["u"]) > 2e-12 for t in result["travel"]):
            flags.append("radial affine length")
    data = samples(m)
    if m.clock != "checks":
        p = sum(w**3 for w in m.weights)
        expected = (4*pi, 48+2*p/3) if m.ruler == "inverse" else (15*pi/4, (127+p)/3)
        if any(abs(q-expected[0]) > 1e-7 or abs(c-expected[1]) > 1e-3 for q, c in data["fits"]):
            flags.append("bending coefficients")
    return dict(flags=flags, solar=solar(m), **data, **result)


def evaluate(part):
    if part == "tests":
        return tests("gravity.orbits.radial.test_exterior", "repo.publication.clock_case.test_case")
    if part == "reference":
        return reference()
    kind, key, ruler = part.split("-")
    return {"station": station_trial, "ray": ray_trial}[kind](Model(key, ruler))


def review(rows):
    flags = []
    for name, old in rows["reference"]["rows"].items():
        if abs(old["impact"]-rows["ray-"+name.replace("/", "-")]["impact"]) > 2e-13:
            flags.append(name+" original minimum")
    cert = certificate()
    tight, loose = cert["uncertainty"]
    if tight["margin"] <= 0 or not loose["zero_reachable"]:
        flags.append("precision certificate")
    for key in CLOCKS:
        if key == "checks":
            continue
        a, b = [rows[f"station-{key}-{r}"] for r in RULERS]
        if (a["errors"][0][0] <= rows["station-one-harmonic"]["errors"][0][1]
                or a["errors"][1][0] >= 0):
            flags.append(key+" placement")
        if key == "one":
            if abs(b["work"]["single"]) > 1e-13 or b["work"]["double"] >= 0:
                flags.append("two surfaces")
            if max(abs(x-1) for x in b["reconstructed_mass"]) > 1e-12:
                flags.append("vacuum control")
        elif abs(b["reconstructed_mass"][-1]-1) < 1e-6:
            flags.append(key+" imposed zero focusing")
        if key == "limit" and max(map(abs, a["work"].values())) > 1e-13:
            flags.append("whole energy")
    separation = {}
    for end in ("infinity", "au"):
        i, h, c = [rows["ray-"+k]["solar"][end] for k in
                   ("one-inverse", "one-harmonic", "checks-harmonic")]
        separation[end] = dict(difference=i["uas"]-h["uas"],
                               narrow=i["narrow"][0]-h["narrow"][1],
                               wide=i["wide"][0]-h["wide"][1])
        if (abs(i["uas"]-c["uas"]) > 1e-7 or not .72 < i["uas"]-h["uas"] < .74
                or not separation[end]["narrow"] > 0 > separation[end]["wide"]):
            flags.append("solar "+end)
    return dict(flags=flags, separation=separation, bounds=cert)


if __name__ == "__main__":
    run("radial-exterior", PARTS, FILES, evaluate, review)
