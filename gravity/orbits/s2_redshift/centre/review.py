"""Replay all campaign reductions and report robustness using saved results only."""

import json
from pathlib import Path
import numpy as np
from rip_queue.verify_composition import BASE, compare
from . import collect, dynamics, field, injections, orbits, radio, transfer
from .. import joint

OUT = Path("build/field-and-observer/centre")


def packet(i):
    obj = json.loads((BASE / (i + ".json")).read_bytes())
    return obj["run"]["parameters"], {k: v["data"] for k, v in obj["files"].items()}


def root(name, n=0):
    i = collect.RUNS["centre-" + name]["final"][n]
    return next(iter(packet(i)[1].values()))


def parents(data):
    return [packet(i) for i in sorted(data["inputs"])]


def without_links(data):
    return {k: v for k, v in data.items() if k != "inputs"}


def resplit(signed, draws):
    # Reuse the same draws and never pool these diagnostics with the frozen score.
    def tail(x):
        return joint.scores(np.array(signed), x)["joint"]["tail"]

    values = [tail(np.random.default_rng(j).permutation(draws)) for j in range(128)]
    return dict(
        swapped=tail(draws[::-1]),
        n_below=sum(x < 0.05 for x in values),
        n=len(values),
        percentiles=np.percentile(values, [0, 10, 50, 90, 100]).tolist(),
    )


def orbit_review():
    out = {}
    states = {
        p["law"] + "/" + p["case"]: files["comparison.json"]["nominal"]["state"]
        for p, files in parents(root("radio"))
    }
    for name in ("exp", "gr", "mutations"):
        obj = root(name)
        panels = parents(obj)
        if orbits.combine(name, panels) != without_links(obj):
            raise ValueError(name)
        for p, files in panels:
            data = files["panel.json"]
            blocks = sorted(parents(data), key=lambda x: x[0]["block"])
            replay = orbits.reduce_panel(p["law"], p["case"], blocks)
            compare(replay, without_links(data), relative=1.0e-12)
            scores = data["score"]
            label = p["law"] + "/" + p["case"]
            result = {k: v for k, v in data.items() if k not in ("inputs", "score")}
            result.update({k: scores[k] for k in ("joint", "astrometry", "spectra")})
            draws = np.array(
                [v["error"] for _, f in blocks for v in f["fit.json"]["draws"]]
            )
            if label in states:
                # Use the exact state that supplied the nominal radio scale.
                # Keep the original shadow and orbit scores and uncertainty draws.
                state = states[label]
                same = joint.scores(np.array(state["signed"]), draws)
                result["using_radio_state"] = {
                    k: same[k] for k in ("joint", "astrometry", "spectra")
                }
            if (
                p["case"] == "flagged"
                or p["law"] == "omitted"
                or label in ("exp/primary", "gr/primary")
            ):
                result["split_check"] = resplit(data["signed"], draws)
            out[label] = result
    return out


def mirror(measured, residual):
    """Conjugate the predicted complex triangle product with the observation fixed."""
    return float(np.mean(abs((measured + residual).conj() - measured) ** 2) ** 0.5)


def same_power(a, b):
    return (
        a["profile"] == b["profile"]
        and a["modulation"][0] == b["modulation"][0]
        and (a["modulation"][1] - b["modulation"][1]) % 180 == 0
    )


def radio_review(orbit):
    out = {}
    obj = root("radio")
    inputs = parents(obj)
    table = transfer.combine(inputs)
    if table != obj["results"]:
        raise ValueError("Radio summary")
    out["summary"] = table
    joint_states = {}
    held = {}
    alignment = {}
    for p, f in inputs:
        z = f["comparison.json"]
        key = p["law"] + "/" + p["case"]
        if transfer.panel(p["law"], p["case"], parents(z)) != without_links(z):
            raise ValueError("Radio input " + key)
        a = z["nominal"]
        alignment[key] = [
            dict(
                scale=x["offset"],
                screen=x["screen"],
                shape=x["shape"],
                same=x["same"],
                same_up_to_reversal=same_power(*x["chosen"]),
                held=x["held"],
            )
            for x in z["controls"]
        ]
        if key in orbit:
            axis = orbit[key]
            state = a["state"]
            delta = abs(np.subtract(state["signed"], axis["signed"]))
            if delta.max() > 0.1:
                raise ValueError("Orbit mismatch " + key)
            joint_states[key] = dict(
                sky=float(delta[:-19].max()),
                velocity=float(delta[-19:].max()),
                theta=abs(state["theta"] - axis["angular"]),
                parameters=np.subtract(state["orbit"], axis["orbit"]).tolist(),
            )
        if key in ("exp/primary", "gr/primary"):
            held[p["law"]] = a["scores"]
    out["orbit_check"] = joint_states
    out["orientation"] = alignment
    checks = {}
    for key in radio.INDEX:
        y = radio.archive(key)
        i, j, k = radio.triples(y)
        measured = y.z[i] * y.z[j] * y.z[k].conj()
        checks[key] = dict(null=float(np.mean(abs(measured) ** 2) ** 0.5))
        for law, rows in held.items():
            z = rows[key]["full"]
            residual = np.array(z["closure_real"]) + 1j * np.array(z["closure_imag"])
            np.testing.assert_allclose(
                np.mean(abs(residual) ** 2) ** 0.5,
                z["closure_rms"],
                atol=1.0e-14,
                rtol=0.0,
            )
            checks[key][law] = dict(
                rms=z["closure_rms"], reverse=mirror(measured, residual)
            )
        if key == radio.HOLD:
            delta = np.subtract(
                *[held[law][key]["full"]["loss_per_bin"] for law in ("exp", "gr")]
            )
            keep = {}
            for s in sorted(set(y.t1) | set(y.t2)):
                mask = np.array([s not in b.split("/")[1].split("-") for b in y.labels])
                keep[s] = dict(
                    bins=int(mask.sum()), difference=float(delta[mask].mean())
                )
            out["omit_station_from_score"] = keep
            groups = np.array([int(b.split("/")[0]) // 6 for b in y.labels])
            out["omit_half_hour_from_score"] = {
                str(v): float(delta[groups != v].mean()) for v in np.unique(groups)
            }
    out["triangle_check"] = checks
    alt = root("radio", 1)
    results = injections.combine(parents(alt))
    if results != alt["results"]:
        raise ValueError("Substitution mismatch")
    out["substitutions"] = {}
    for mode in ("clean", "thermal", "gains"):
        rows = [
            x
            for k, x in results.items()
            if k.startswith(("exp/gr/100/", "gr/exp/100/")) and k.endswith("/" + mode)
        ]
        out["substitutions"][mode] = {
            k: sum(x[k] for x in rows) for k in ("count", "within", "better")
        }
    return out


def uniform(law, q, amp):
    """Exact outgoing radial solution on the recorded timestamps for constant storage."""
    r = field.SITES[:, None]
    t = np.arange(769) / 64.0
    x = amp * np.maximum(0.0, 1 - (2 * (r - 5 - t)) ** 2) ** 5 / r
    return dynamics.local(law, q / r + x)[0] / dynamics.local(law, q / r)[0] - 1


def wave_review():
    obj = root("field")
    panels = parents(obj)
    replay = field.combine(panels)
    # The critical impact root may differ in its last digits between math libraries.
    # The decisions, reference intervals and all other controls must match exactly.
    for law, values in replay["measured"].items():
        archived = obj["measured"][law]["shadow"]
        for x, y in zip(values["shadow"], archived, strict=True):
            np.testing.assert_allclose(
                x.pop("excess"), y.pop("excess"), atol=1e-14, rtol=0.0
            )
    if replay != without_links(obj):
        raise ValueError("Field summary")
    direct = {n: [] for n in field.LEVELS}
    out = {}
    for p, f in panels:
        z = f["panel.json"]
        packets = parents(z)
        if field.panel(p["law"], p["storage"], packets) != without_links(z):
            raise ValueError("Field panel")
        if p["storage"] == "uniform":
            for par, files in packets:
                exact = uniform(p["law"], float(par["load"]), float(par["strength"]))
                e = np.max(abs(exact - files["wave.json"]["traces"]), axis=1) / np.max(
                    abs(exact), axis=1
                )
                direct[par["n"]].append(e)
    out["uniform_errors"] = {
        str(n): np.max(rows, axis=0).tolist() for n, rows in direct.items()
    }
    for mode in field.STORAGE:
        rows = [x for p in obj["panels"] if p["storage"] == mode for x in p["rows"]]
        err = np.array([x["errors"] for x in rows])
        out[mode] = dict(
            below=np.sum(err[:, -1, :] < 0.01, axis=0).tolist(),
            worst=np.max(err, axis=(0, 2)).tolist(),
            best_final_max=float(err[:, -1, :].max(axis=1).min()),
            reduction=np.percentile(
                err[:, -2, :] / err[:, -1, :], [0, 50, 100]
            ).tolist(),
            defect=max(x["defects"][-1] for x in rows),
        )
    return out


def main():
    verified = [collect.verify(name) for name in collect.RUNS]
    checksums = json.loads(Path(__file__).with_name("digests.json").read_text())
    if checksums != {i: h for entry in verified for i, h in entry["roots"].items()}:
        raise ValueError("Changed terminal packet")
    orbit = orbit_review()
    results = dict(
        verified=verified, stellar=orbit, radio=radio_review(orbit), field=wave_review()
    )
    OUT.mkdir(exist_ok=True, parents=True)
    (OUT / "review.json").write_text(
        json.dumps(results, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
    print(
        "Verified",
        sum(x["verified"] for x in verified),
        "packets. Replayed all reductions.",
    )


if __name__ == "__main__":
    main()
