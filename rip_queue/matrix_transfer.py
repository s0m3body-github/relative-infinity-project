"""Freeze independently calibrated radial interactions and forecast the other beams."""

import sys
import numpy as np
from .backward_comparison import intervals
from .exchange_moments import selected
from .matrix_search import Detector, PARAMS, SHARDS
from .parallel_reductions import parents
from .science import evidence, verdict


def freeze(records, model, energy, families=PARAMS):
    if (
        len(records) != SHARDS * len(families)
        or {(r["family"], r["shard"]) for r in records}
        != {(k, b) for k in families for b in range(SHARDS)}
        or any((r["model"], r["energy"]) != (model, energy) for r in records)
    ):
        raise ValueError("Missing or duplicated search preparations")
    result = {}
    for name in families:
        group = [r for r in records if r["family"] == name]
        winner = min(group, key=lambda r: (r["score"], r["shard"]))
        result[name] = {
            k: winner[k]
            for k in (
                "score",
                "strengths",
                "prediction",
                "band_residual",
                "shard",
                "rows",
            )
        }
        result[name].update(
            sampled_passes=sum(r["sampled_passes"] for r in group),
            trials=sum(r["trials"] for r in group),
        )
    return dict(model=model, energy=energy, best=result)


def forecast(record, cal, *, calibration=("34", 100.0)):
    if (cal["model"], cal["energy"]) != calibration:
        raise ValueError("Wrong calibration beam")
    rows = record["rows"]
    blind = all("data" not in r for r in rows)
    if blind:
        rows = [
            dict(r, channel=ch)
            for r in rows
            for ch in ("excitation", "two_s", "two_p", "lam", "real", "imag")
        ]
    detector = Detector(record, rows)
    null = detector.predict("quadrupole", np.zeros(2))[0]
    if not blind:
        lo, hi = intervals(rows)
        obs = np.array([r["data"]["observed"] for r in rows])
        ref = np.array(
            [
                r.get("reference") if r.get("reference") is not None else np.nan
                for r in rows
            ]
        )
        frozen = np.array([r.get("frozen", np.nan) for r in rows])
        priority = (lo <= ref) & (ref <= hi)
        protected = priority & (
            ((lo <= null) & (null <= hi)) | ((lo <= frozen) & (frozen <= hi))
        )
        williams = record["energy"] == 54.4
        ids = selected(rows, lo, hi, "controls") if williams else []

    def score(p):
        r = dict(prediction=p.tolist())
        if not blind:
            diff = p - obs
            passes = (lo <= p) & (p <= hi)
            r.update(
                signed_residual=diff.tolist(),
                total=int(passes.sum()),
                priority=int((passes & priority).sum()),
                protected=int((passes & protected).sum()),
                williams_selected=bool(passes[ids].all()) if williams else None,
            )
        return r

    results = {"null": score(null)}
    for family, winner in cal["best"].items():
        par = np.asarray(winner["strengths"])
        for law, scale in [
            ("constant", 1.0),
            ("constant-transit-phase", np.sqrt(record["energy"] / cal["energy"])),
        ]:
            results[family + "/" + law] = score(
                detector.predict(family, par * scale)[0]
            )
    out = dict(
        model=record["model"],
        energy=record["energy"],
        rows=rows,
        scores=results,
        blind=blind,
    )
    if not blind:
        out.update(
            priority_count=int(sum(priority)),
            protected_count=int(sum(protected)),
            band=np.stack((lo, hi), axis=1).tolist(),
        )
    return out


if __name__ == "__main__":
    mode, model, e = sys.argv[1:]
    energy = float(e)
    if mode == "freeze":
        packets, hashes = parents("hydrogen-matrix-search")
        r = freeze([f["matrix-search.json"] for _, f in packets], model, energy)
    else:
        packets, hashes = parents(
            ("hydrogen-matrix-freeze", "hydrogen-matrix-detector"),
            revision_group=lambda p: "action" in p,
        )
        files = {k: v for _, f in packets for k, v in f.items()}
        d = files["matrix-detector.json"]
        if (d["model"], d["energy"]) != (model, energy):
            raise ValueError("Wrong forecast detector")
        r = forecast(d, files["matrix-freeze.json"])
    evidence("matrix-" + mode, dict(inputs=hashes, **r))
    verdict("diagnostic")
