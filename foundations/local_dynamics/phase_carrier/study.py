"""Generate signed optical comparisons and exact local carrier examples."""

import argparse
import csv
from fractions import Fraction as Q
from math import lcm, sqrt
from pathlib import Path

from .carrier import move_rank, path_protocol, site_budgets, spectator
from .memory import certified_sizes

HERE = Path(__file__).resolve().parent


def table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def save(path, rows):
    with path.open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def optical(out):
    rows = []

    def record(readout, setting, observed, spread, local, reference, counter, ideal):
        rows.append(
            dict(
                readout=readout,
                setting=setting,
                observed=float(observed),
                published_or_graphic_error=float(spread),
                local=float(local),
                conventional=float(reference),
                alternative=float(counter),
                ideal=float(ideal),
                local_minus_observed=float(local - observed),
                standard_minus_observed=float(reference - observed),
                local_minus_standard=float(local - reference),
                alternative_minus_observed=float(counter - observed),
                ideal_minus_observed=float(ideal - observed),
            )
        )

    for row in table(HERE / "data/grangier_bars.csv"):
        x, top, bottom = (Q(row[k]) for k in ("x_px", "top_px", "bottom_px"))
        y = (top + bottom) / 2
        if row["figure"] == "2":
            activity = (x - 83) / 548
            obs = (476 - y) / 300
            # One tagged exclusive event plus uncorrelated additional cascades.
            single = 1 + activity
            joint = 2 * activity + activity**2
            ref = 1 - 1 / (1 + activity) ** 2
            record(
                "Grangier alpha",
                float(activity),
                obs,
                (bottom - top) / 600,
                joint / single**2,
                ref,
                Q(1),
                Q(0),
            )
        else:
            activity = (x - 138) / 546
            obs = 1 - (y - 168) / 6400
            contrast = Q("0.987")  # Separate ungated apparatus measurement.
            record(
                "Grangier visibility",
                float(activity),
                obs,
                (bottom - top) / 12800,
                contrast,
                contrast,
                Q(0),
                Q(1),
            )

    for row in table(HERE / "data/thorn_table1.csv"):
        # Only trial 4 has a published accidentals calculation.
        if row["trial"] == "4":
            acc = Q("0.0164")
            record(
                "Thorn g2 with accidentals",
                4,
                Q(row["g2"]),
                Q(row["reported_error"]),
                acc,
                acc,
                Q(1),
                Q(0),
            )
        record(
            "Thorn g2 ideal source",
            row["trial"],
            Q(row["g2"]),
            Q(row["reported_error"]),
            Q(0),
            Q(0),
            Q(1),
            Q(0),
        )
    save(out / "optical_readouts.csv", rows)
    scores = []
    for kind in dict.fromkeys(r["readout"] for r in rows):
        group = [r for r in rows if r["readout"] == kind]
        scores.append(
            dict(
                readout=kind,
                size=len(group),
                **{
                    k.replace("_minus_observed", "_rms"): sqrt(
                        sum(r[k] ** 2 for r in group) / len(group)
                    )
                    for k in (
                        "local_minus_observed",
                        "standard_minus_observed",
                        "alternative_minus_observed",
                        "ideal_minus_observed",
                    )
                },
            )
        )
    save(out / "optical_scores.csv", scores)


def route_examples(out):
    rows = []
    for turns in (Q(0), Q(1, 4), Q(1, 2), Q(3, 4)):
        events = list(path_protocol(turns))
        scale = lcm(
            *(q.denominator for _, _, state in events for q in site_budgets(state))
        )
        before = [0, scale, 0]
        histories = [(1, r) for r in range(scale)]
        for name, edge, state in events:
            after = [int(q * scale) for q in site_budgets(state)]
            if edge is not None:
                old = histories
                histories = [move_rank(before, after, edge, s, k) for s, k in old]
                assert [
                    move_rank(after, before, edge, s, k) for s, k in histories
                ] == old
            assert sorted(histories) == [
                (s, k) for s, n in enumerate(after) for k in range(n)
            ]
            rows.append(
                dict(
                    phase_turns=turns,
                    event=name,
                    ranks=scale,
                    left=after[0],
                    middle=after[1],
                    right=after[2],
                    initial_rank_destinations=" ".join(
                        f"{s}/{k}" for s, k in histories
                    ),
                )
            )
            before = after
    save(out / "three_site_events.csv", rows)
    sizes = certified_sizes()
    save(
        out / "phase_memory.csv",
        [
            dict(
                encoding=name,
                absolute_tolerance="1/1000",
                min_labels=n,
                previous_error_lower=prev[0],
                previous_error_upper=prev[1],
                attained_error_lower=now[0],
                attained_error_upper=now[1],
            )
            for name, (n, prev, now) in zip(
                ("deterministic", "randomized_sinusoidal"), sizes, strict=True
            )
        ],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/phase-carrier"))
    out = p.parse_args().out
    out.mkdir(parents=True, exist_ok=True)
    route_examples(out)
    save(out / "spectator.csv", spectator())
    optical(out)
