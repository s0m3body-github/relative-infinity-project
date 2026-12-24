"""Choose an early lunar material offset on earlier nights and transfer it unchanged."""

import sys
from collections import defaultdict
from math import sqrt, isclose
from statistics import mean
from .parallel_reductions import parents
from .science import evidence, verdict


def split_nights(rows):
    nights = sorted({r[0][:10] for r in rows})
    return set(nights[: len(nights) // 2])


def score(rows):
    nights = defaultdict(list)
    for utc, _, candidate, reference in rows:
        nights[utc[:10]].append((candidate, reference))
    if not nights:
        raise ValueError("Empty lunar panel")

    def rms(i):
        return sqrt(
            mean(mean(row[i] ** 2 for row in values) for values in nights.values())
        )

    c, r = rms(0), rms(1)
    return dict(
        points=len(rows),
        nights=len(nights),
        candidate_m=c,
        de421_m=r,
        difference_m=c - r,
    )


def monthly(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[row[0][:7]].append(row)
    return {m: score(g) for m, g in sorted(groups.items())}


def analyse(model, extended=False):
    settings = range(33 if extended else 17)
    recipes = (
        ("lunar-joint-profile", "lunar-offset-transfer")
        if extended
        else "lunar-joint-profile"
    )
    packets, hashes = parents(recipes, revision_group=lambda p: p["setting"] > 16)
    panels = {}
    identity = {}
    for p, files in packets:
        d = files["lunar-joint.json"]
        if p["model"] != model or any(d[k] != v for k, v in p.items()):
            raise ValueError("Changed lunar preparation")
        key = (d["resolution"], d["setting"])
        panels[key] = {}
        for name, value in d["panels"].items():
            rows = value["residuals"]
            ids = [(u, t, r) for u, t, _, r in rows]
            if identity.setdefault(name, ids) != ids or not isclose(
                score(rows)["candidate_m"],
                value["candidate"]["equal_night_rms_m"],
                abs_tol=1e-12,
            ):
                raise ValueError("Changed lunar reference, sample or weighting")
            panels[key][name] = rows
    if set(panels) != {(r, i) for r in ("nominal", "fine") for i in settings}:
        raise ValueError("Require every specified setting at each resolution")
    train = split_nights(panels["nominal", 0]["original"])

    def subset(rows, early):
        return [r for r in rows if (r[0][:10] in train) == early]

    loss = {}
    for i in settings:
        early = subset(panels["nominal", i]["original"], True)
        loss[i] = (
            score(early)["candidate_m"],
            max(x["candidate_m"] for x in monthly(early).values()),
        )
    choices = dict(
        central=0,
        minimum_rms=min(loss, key=lambda i: (loss[i][0], i)),
        minimum_worst_month=min(loss, key=lambda i: (loss[i][1], i)),
    )
    out = {}
    for rule, i in choices.items():
        out[rule] = {}
        for res in ("nominal", "fine"):
            raw = panels[res, i]
            held = {n: subset(rows, False) for n, rows in raw.items()}
            out[rule][res] = dict(
                full={n: score(v) for n, v in raw.items()},
                held={n: score(v) for n, v in held.items()},
                months={n: monthly(v) for n, v in held.items()},
            )
    return dict(
        model=model,
        inputs=hashes,
        training_nights=sorted(train),
        training_scores=loss,
        settings=choices,
        results=out,
    )


if __name__ == "__main__":
    evidence("lunar-chronology", analyse(sys.argv[1], sys.argv[2:] == ["extended"]))
    verdict("diagnostic")
