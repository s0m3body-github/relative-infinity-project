"""Post-run diagnostics using only the signed records and the frozen model outputs."""

import json
import math
import numpy as np
from gravity.orbits.s2_redshift import observations, joint
from .audit import STUDIES, BUILD
from . import binary, verify, clocks, closure


def squared(values, cov):
    return np.sum(values * np.linalg.solve(cov, values.T).T, axis=1)


def deletion(signed, errors, remove):
    """Same simulations and split. Partition the joint square into retained and conditional parts."""
    n = len(errors) // 2
    cov = np.cov(errors[:n].T)
    data = np.vstack((signed, errors[n:]))
    keep = np.delete(np.arange(len(signed)), remove)
    cond = np.linalg.solve(cov[np.ix_(keep, keep)], cov[np.ix_(keep, remove)]).T
    v = cov[np.ix_(remove, remove)] - cond @ cov[np.ix_(keep, remove)]
    residual = data[:, remove] - data[:, keep] @ cond.T
    rest = squared(data[:, keep], cov[np.ix_(keep, keep)])
    cost = squared(residual, v)
    np.testing.assert_allclose(rest + cost, squared(data, cov), rtol=1.0e-10)

    def row(q):
        return dict(
            square=float(q[0]), tail=float((1 + np.sum(q[1:] >= q[0])) / len(q))
        )

    return dict(
        full=row(rest + cost),
        retained=row(rest),
        conditional=row(cost),
        conditional_mas=residual[0].tolist(),
        signed_mas=data[0, remove].tolist(),
    )


def orbit_scores(panel, children, states):
    errors = np.asarray(
        [
            u["error"]
            for p, f in sorted(children, key=lambda x: x[0]["block"])
            for u in f["fit.json"]["draws"]
        ]
    )
    base = np.array(panel["signed"])
    out = dict(
        precision=panel["precision"],
        rms_mas=panel["rms_sky"],
        rms_kms=panel["rms_velocity"],
        draws=len(errors),
        failures=sum(t < 0.05 for t in panel["permutations"]),
        shuffled_range=[min(panel["permutations"]), max(panel["permutations"])],
        radio_states={},
    )
    if panel["case"] == "flagged":
        dates = [r[0] for r in observations.positions() if r[0] >= "2018"]
        i = dates.index("2018-09-03")
        out["september"] = deletion(base, errors, [i, i + len(dates)])
    for key, state in states.items():
        law = "gr" if state["law"] == "alternating" else state["law"]
        if (law, state["case"]) != (panel["law"], panel["case"]):
            continue
        residual = np.array(state["signed"])
        out["radio_states"][key] = dict(
            tail=joint.scores(residual, errors)["joint"]["tail"],
            theta_difference=state["theta"] - panel["angular"],
            max_mas=float(np.max(abs(residual[:-19] - base[:-19]))),
            max_kms=float(np.max(abs(residual[-19:] - base[-19:]))),
        )
    return out


def optical_fit(y, survey):
    """Check the stored, unconstrained Gemini fits without changing the optical estimates."""
    r, s, i, *_ = y["theta"]
    k1, k2 = y["theta"][9], y["k2"]
    geo = binary.geometry(k1, k2, r, s, i)
    gates = {
        "k1": abs(k1 - 616.9) <= 10,
        "keck": abs(k1 - 616.6) <= 27.8,
        "inclination": abs(i - 84.4) <= 4.6,
    }
    for key, box in binary.CAL.items():
        gates[key] = all(abs(x - v) <= 2 * e for x, (v, e) in zip(geo, box))
    rates, feedback = binary.power(np.asarray([geo]), "common")
    limits = binary.interval(binary.calibrations()[0])
    lo = max(limits[0], survey[0])
    hi = min(limits[1], survey[1])
    out = {}
    for law, arr in rates.items():
        rate = float(arr[0])
        F = float(feedback[0])
        a = max(0.0, (1 - rate / hi) / F)
        b = min(1.0, (1 - rate / lo) / F)
        out[law] = dict(
            stationary=rate, synchronous=rate / (1 - F), spin=[a, b] if a <= b else None
        )
        for label, cal in zip(("eight", "eleven"), binary.calibrations()):
            result = binary.ec.evaluate(cal, out[law]["synchronous"] * 1e-12, 0)
            out[law][label] = dict(
                square=result["joint_square"],
                limit=result["threshold"],
                signed_s=result["residuals_s"],
            )
    tests = [out[k]["spin"] for k in ("gr", "junction-rms", "junction-spectrum")]
    interval = None
    if all(tests):
        a, b = max(v[0] for v in tests), min(v[1] for v in tests)
        if a <= b:
            interval = [a, b]
    return dict(
        k1=k1,
        k2=k2,
        gates=gates,
        linked=all(gates.values()),
        geometry=geo,
        rates=out,
        common_spin=interval,
    )


def apertures(survey):
    opt = {}
    for path in sorted(binary.RESULTS.glob("*-geometry.json")):
        y = json.loads(path.read_bytes())
        key = path.name.split("-")[0]
        opt[key] = optical_fit(y["best"], survey)
        opt[key]["configuration"] = y["configuration"]
    return opt


def optical_review(z):
    opt = apertures(z["survey"])
    a, b, c = z["timing"][1]["quadratic"]
    # Preserve the two free K2 holdout cases and separate them from design speeds.
    grouped = {}
    for key in ("roche", "free_modulation"):
        rows = z["results"]["common/" + key]
        grouped[key] = dict(bootstrap=rows["bootstrap"], fixed=rows["fixed"])
    counts = {
        k: {law: [v["linked"], v["shared_with_gr"]] for law, v in row["laws"].items()}
        for k, row in z["results"].items()
        if k.split("/")[1] in binary.CAL
    }
    return dict(
        unforced=opt,
        band=z["survey"],
        clock_bounds=z["timing"],
        journal_min=c - b * b / (4 * a),
        groups=grouped,
        counts=counts,
        example=z["results"]["common/brown"]["laws"]["junction-rms"]["common"],
    )


def clocks_review(c):
    proper = c["tests"]["proper"]
    ranges = []
    for z in [proper["primary"], *proper["sensitivity"]]:
        if z["rho"] != 0:
            continue
        rows = []
        for i, p in enumerate(z["motion"]["points"]):
            eps = (2 * clocks.PIXELS[i][3] + z["pad"]) / (371.0 if i < 3 else 75.1)
            lo, hi = p["speed_range"]
            need = lambda shift: clocks.C * math.sqrt(max(0.0, -2 * shift * 1.0e-15))
            a = max(lo, need(p["observed"] + eps)) / p["rms"]
            b = min(hi, need(p["observed"] - eps)) / p["rms"]
            rows.append(
                dict(index=i, rms=p["rms"], minimum=a, maximum=b, supported=a <= b)
            )
        ranges.append(
            dict(
                pad=z["pad"],
                individual=rows,
                lower=max(rows, key=lambda t: t["minimum"]),
                upper=min(rows, key=lambda t: t["maximum"]),
            )
        )
    return dict(
        primary=proper["primary"],
        scale_tests=ranges,
        alternatives={
            law: {k: t["primary"][k]["signed"] for k in ("lithium", "muon")}
            for law, t in c["tests"].items()
        },
    )


def influence(table):
    from itertools import combinations

    data = {name: z for name, z in table["triangles"].items() if z["separate"]}
    edges = sorted({edge for key in data for edge in combinations(key.split("-"), 2)})

    def omit(excluded):
        kept = [
            t
            for k, t in data.items()
            if not any(set(e) <= set(k.split("-")) for e in excluded)
        ]
        n = sum(t["n"] for t in kept)
        return dict(
            n=n,
            triangles=len(kept),
            **{
                field: math.fsum(t["n"] * t[field] for t in kept) / n
                for field in ("mse", "opposite")
            },
        )

    full = omit([])
    if full["n"] != table["held"] or not math.isclose(
        full["mse"], table["mse"], rel_tol=1e-12
    ):
        raise ValueError("Inconsistent held loss")
    each = {"-".join(e): omit([e]) for e in edges}
    short = each["JC-SM"]
    return dict(
        full=full,
        without=each,
        without_both=omit([("JC", "SM"), ("AA", "AP")]),
        fraction_on_JC_SM=1 - short["mse"] * short["n"] / (full["mse"] * full["n"]),
    )


def radio_review(results, nominal):
    day = [k for k in nominal["gr"]["scores"] if k.startswith("097-")]
    panel = {}
    for table in day:
        panel[table] = {
            law: influence(z["scores"][table]) for law, z in nominal.items()
        }
    for key, by_law in panel.items():
        ref = by_law["gr"]
        for law, d in by_law.items():
            d["difference"] = d["full"]["mse"] - ref["full"]["mse"]
            d["switches"] = [
                e
                for e, a in d["without"].items()
                if (a["mse"] - ref["without"][e]["mse"]) * d["difference"] < 0
            ]
            tests = [
                row["tables"][key]
                for row in results["paired"]
                if row["law"] == ("harmonic" if law == "gr" else law)
            ]
            d["settings"] = len(tests)
            d["chosen_better"] = sum(
                t["gr_sign_cost" if law == "gr" else "sign_cost"] < 0 for t in tests
            )
            d["beats_gr"] = None if law == "gr" else sum(t["mse"] < 0 for t in tests)
    return panel


def main():
    audits = {}
    states = {}
    nominal = {}
    stellar = {}

    def capture(recipe, p, z, children):
        if (
            recipe == "grsr-visibility"
            and (z["n"], z["offset"], z["screen"]) == closure.t.NOMINAL
        ):
            states[f'{p["law"]}/{p["case"]}/224'] = z["state"]
            if p["case"] == "primary":
                nominal[p["law"]] = z
        elif recipe == "grsr-common":
            states[f'{p["law"]}/{p["case"]}/{p["n"]}'] = z["state"]
        elif recipe == "grsr-orbit-panel":
            stellar[p["law"] + "/" + p["case"]] = orbit_scores(z, children, states)

    roots = {}
    order = sorted(
        STUDIES,
        key=lambda n: n.split("-", 1)[1] in ("exp", "gr", "harmonic", "omitted"),
    )
    for name in order:
        roots[name[5:]], audits[name] = verify.verify(name, capture)
        print(name, audits[name], flush=True)
    records = {k: r for v in stellar.values() for k, r in v["radio_states"].items()}
    if len(records) != 99 or len(stellar) != 34 or set(records) != set(states):
        raise ValueError("Incomplete cross-check of stellar parameters")
    ext = roots["exterior"]
    low = max(
        [float(t["credible68_low"]) for t in ext["exteriors"]["gr"]["shadow"]]
        + [ext["exteriors"]["gr"]["m87_profiles"]["combined"]["quantiles"][0]]
    )
    high = min(
        [float(t["credible68_high"]) for t in ext["exteriors"]["gr"]["shadow"]]
        + [ext["exteriors"]["gr"]["m87_profiles"]["combined"]["quantiles"][-1]]
    )
    exteriors = {
        law: {
            k: z[k]
            for k in (
                "sgr",
                "shadow",
                "m87",
                "m87_profiles",
                "m87_one_percent_sensitivity",
            )
        }
        for law, z in ext["exteriors"].items()
    }
    metrics = dict(
        audits=audits,
        draws=sum(v["draws"] for v in stellar.values()),
        orbits=stellar,
        intersection=[low, high],
        exteriors=exteriors,
        contact_intervals=ext["contact_intervals"],
        matched_gr_max=np.max(
            [
                q["matched_gr_max"]
                for q in ext["paired"].values()
                if q["law"] == "alternating"
            ],
            axis=0,
        ).tolist(),
        radio=radio_review(roots["closure"], nominal),
        binary=optical_review(roots["binaries"]),
        clocks=clocks_review(roots["clocks"]),
    )
    BUILD.mkdir(parents=True, exist_ok=True)
    (BUILD / "review.json").write_text(
        json.dumps(metrics, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
