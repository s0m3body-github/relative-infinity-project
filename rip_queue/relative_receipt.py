"""Audit each saved inverse trial, bound the kinetic law, and replay selected columns."""

from collections import Counter
import json
from pathlib import Path
import numpy as np
from . import excitation_donors as donors, excitation_inverse as inv
from . import relative_motion as rel, relative_sweep, radial_supply as supply
from .backward_ladder import values
from .g_return import jsonable, polarimeter
from .radial_receipt import sign
from .data import save, sha

INPUT = donors.INPUT
BASE = Path("repo/continuity/hydrogen-radial.json")
OUT = Path("repo/continuity/hydrogen-relative.json")
ROOT = rel.ROOT


def shards(label):
    for i in range(2):
        f = ROOT / f"{label}-{i}.jsonl"
        yield i, [json.loads(row) for row in f.read_bytes().splitlines()]


def motion():
    rows = {}
    duplicates = []
    for i, chunk in shards("relative"):
        for (size, r), d in zip(relative_sweep.cases(i), chunk, strict=True):
            if (size, r) != (d["size"], d["radius"]):
                raise ValueError("Wrong affinity job")
            key = f"{size}-{r:g}"
            if key in rows:
                if rows[key] != d:
                    raise ValueError("Repeated cases disagree")
                duplicates.append(key)
            rows[key] = d
    anchors = [d for d in rows.values() if d["size"] == 142 and d["radius"] <= 8]
    anchors.sort(key=lambda d: d["radius"])
    if len({tuple(d["weights"]) for d in anchors}) != 1:
        raise ValueError("For mixtures the same trial state must be used throughout")
    envelope = []
    for i, extra in enumerate((0, 1, 10)):
        # For R < 1/4 use the total allowed slowdown weight (<1).
        # Above it use the single common variational allowance once.
        coefficients = []
        for d, u in zip(anchors, anchors[1:]):
            cap = d["caps"][i]
            if cap["extra_cm"] != extra:
                raise ValueError("Different correction assumption")
            coefficients.append(
                rel.born_limit(u["radius"], cap["negative_magnitude_upper"])
            )
        envelope.append(
            dict(
                extra_cm=extra,
                intervals=coefficients,
                total_bound=max(coefficients) + rel.born_limit(0.25, 1) + 1e-10,
            )
        )
    return dict(
        cases=rows,
        repeats=duplicates,
        knots=[d["radius"] for d in anchors],
        mixture=envelope,
    )


def observations():
    rows = json.loads(BASE.read_bytes())["measurements"]["54.4"]
    angles, h, w, k = inv.shapes()
    for a, y, width, reference in zip(angles, h, w, k, strict=True):
        rows.append(
            dict(
                angle=a,
                panel="2p normalized",
                channel="p_over_Q",
                observed=y,
                lower=y - width,
                upper=y + width,
                reference=reference,
                reference_signed=(reference - y) / width,
                priority=True,
            )
        )
    rows.append(
        dict(
            angle=None,
            panel="Williams integral",
            channel="integral",
            observed=2.79,
            lower=2.55,
            upper=3.03,
            reference=2.8526,
            reference_signed=(2.8526 - 2.79) / 0.24,
            priority=True,
        )
    )
    return rows


def replay(atom, trial, obs, explicit):
    donor = trial["donor"]
    b = inv.beam(INPUT, atom, trial["last"])
    x = np.array(trial["x"])
    wave, cost = b.restore(x, "other" if explicit else donor)
    if explicit:
        paid = donors.verify(atom, b, x, donor)
        cost.update(paid)
        if (
            max(
                paid[k]
                for k in ("column_defect", "reciprocity_defect", "unitarity_defect")
            )
            > 1e-9
        ):
            raise ArithmeticError("Invalid completed column")
    det, y = values(wave, 54.4, b.det.rows)
    q = supply.counts(wave, supply.project(wave, 320))[0]
    prediction = np.r_[
        y,
        [q["prediction"] for q in polarimeter(wave)],
        [det[a]["two_p"] / q["two_p"] for a in inv.shapes()[0]],
        q["two_p"],
    ]
    defect = max(abs(b.readings(x)[0] - prediction))
    signed = np.array([sign(r, v) for r, v in zip(obs, prediction, strict=True)])
    if defect > 1e-9 or not np.array_equal(b.mask, [r["priority"] for r in obs]):
        raise ArithmeticError("Detector mismatch")
    james = np.pi * 0.678
    return dict(
        cost=cost,
        defect=defect,
        integrals=q,
        james_signed=(q["two_p"] - james) / (0.1 * james),
        p20=det[20]["two_p"],
        p60=det[60]["two_p"],
        ratio=det[20]["two_p"] / det[60]["two_p"],
        predictions=prediction,
        signed=signed,
        priority=inv.rp.summary(signed[b.mask]),
        all_rows=inv.rp.summary(signed),
    )


def audit(group):
    explicit = group == "donors"
    module = donors if explicit else inv
    fields = (
        ("donor", "fraction", "last", "mode", "seed")
        if explicit
        else ("atoms", "donor", "scale", "last", "mode", "seed")
    )
    n = 0
    fits = []
    inputs, channels = sha(INPUT), sha(donors.LEDGER)
    for shard, chunk in shards(group):
        jobs = module.jobs(INPUT, shard, 4, 240 if explicit else 180)
        for task, f in zip(jobs, chunk, strict=True):
            if (
                tuple(f[k] for k in (*fields, "steps")) != task[1:]
                or f["inputs"] != inputs
                or explicit
                and (
                    f["channels"] != channels
                    or f["atoms"] != "34+36"
                    or f["scale"] != "williams"
                )
            ):
                raise ValueError("Unexpected job")
            n += 1
            x = np.array(f["x"])
            if not np.isfinite(x).all() or abs(x @ x - f["norm_sq"]) > 1e-10:
                raise ArithmeticError("Bad amplitude")
            err, room = 0.0, np.inf
            for atom in f["atoms"].split("+"):
                b = inv.beam(INPUT, atom, f["last"])
                delta = b.change(x)
                for t, (j, a, _, s) in enumerate(b.det.names):
                    if {
                        "p": a == 1,
                        "singlet": s == 1,
                        "triplet": s == 0,
                        "above2": j <= 2,
                        "both": False,
                    }[f["mode"]] and delta[t] != 0:
                        raise ValueError("Inactive channel changed")
                y = b.readings(x)[0]
                mask = b.mask.copy()
                if f["scale"] == "free":
                    mask[-1] = False
                widths = np.where(y > b.obs, b.above, b.below)
                err = max(err, max(abs((y - b.obs) / widths)[mask]))
                cap = (
                    donors.pools(atom, f["donor"])[: len(b.el)] * f["fraction"]
                    if explicit
                    else b.capacity(f["donor"])
                )
                room = min(room, min(cap - b.delta(x)))
            if abs(err - f["worst"]) > 1e-8 or abs(room - f["remaining"]) > 1e-10:
                raise ArithmeticError("Changed training score")
            if err <= 1 and room >= 0:
                fits.append(f)
    return n, fits


def main():
    obs = observations()
    result = dict(
        files={
            f.name: sha(f)
            for label in ("inverse", "donors", "relative")
            for f in ROOT.glob(label + "-*.jsonl")
        },
        channels=sha(donors.LEDGER),
        inputs=sha(INPUT),
        measurements=sha(BASE),
        shapes=sha(inv.TABLE),
        observations=obs,
        kinetic=motion(),
    )
    result["bare"] = {
        a: replay(
            a,
            dict(donor="other", last=24, x=np.zeros(inv.beam(INPUT, a, 24).dim)),
            obs,
            False,
        )
        for a in ("34", "36", "g2", "12")
    }
    for group in ("inverse", "donors"):
        n, fits = audit(group)
        print(group, n, len(fits), flush=True)
        explicit = group == "donors"

        def family(f):
            return "-".join(
                [f["donor"], f["mode"]]
                if explicit
                else [f["atoms"], f["donor"], f["scale"]]
            )

        panels = {}
        for label in sorted({family(f) for f in fits}):
            subset = [f for f in fits if family(f) == label]
            panels[label] = dict(
                passes=len(subset),
                first_cut=min(f["last"] for f in subset),
                modes=Counter(f["mode"] for f in subset),
            )
            if explicit:
                panels[label]["smallest_fraction"] = min(f["fraction"] for f in subset)
            if (
                explicit
                and (subset[0]["mode"] == "both" or label == "other-triplet")
                or not explicit
                and label
                in (
                    "34+36+g2-other-williams",
                    "34+36+g2-elastic-williams",
                    "34+36+g2-other-free",
                )
            ):
                f = min(subset, key=lambda d: (d.get("fraction", 1), d["norm_sq"]))
                panel = panels[label]
                panel["trial"] = f
                panel["scores"] = {
                    a: replay(a, f, obs, explicit) for a in f["atoms"].split("+")
                }
                print(label, f.get("fraction"), f["last"], f["norm_sq"], flush=True)
                if not explicit:
                    b = inv.beam(INPUT, "12", f["last"])
                    x = np.array(f["x"])
                    margin = min(b.capacity(f["donor"]) - b.delta(x))
                    panel["small_margin"] = margin
                    if margin >= 0:
                        panel["small"] = replay("12", f, obs, False)
        result[group] = dict(trials=n, passes=len(fits), panels=panels)
    from . import third_debit

    result["third_shell"] = third_debit.replay(result["donors"]["panels"])
    from . import relative_transfer

    result["selection"] = relative_transfer.choose(
        result, replay, json.loads(BASE.read_bytes())["measurements"]
    )
    save(OUT, jsonable(result))


if __name__ == "__main__":
    main()
