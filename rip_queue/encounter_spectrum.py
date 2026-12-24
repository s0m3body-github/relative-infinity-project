"""Score energy-dependent encounters across all archived detectors with the original 100 eV training."""

import sys
import numpy as np

from quantum.electron_current.collision_light.response.distorted_return import (
    encounter_spectrum as law,
)
from .backward_comparison import intervals, signed
from .encounter_fractions import DONORS
from .parallel_reductions import parents
from .science import evidence, verdict

ENERGIES = (16.5, 30.0, 40.0, 50.0, 54.0, 54.4, 100.0)


def training(panels, donor):
    panel = panels["34@100"]
    rows = panel["rows"]
    if len(rows) != 25 or any(r["channel"] != "excitation" for r in rows):
        raise ValueError("Missing primary training count")
    return law.train(
        panel["donors"][donor]["pair"],
        *([r["data"][key] for r in rows] for key in ("observed", "lower", "upper")),
    )


def score(panels, donor, fractions):
    scores = {}
    for key, panel in panels.items():
        rows = panel["rows"]
        energy = float(key.split("@")[1])
        values = law.detector(panel["donors"][donor]["pair"], fractions[f"{energy:g}"])
        lo, hi = intervals(rows)
        valid = (lo <= values) & (values <= hi)
        widths = signed(rows, values)
        scores[key] = {
            name: [int(sum(valid[ids])), len(ids)]
            for name, ids in panel["selections"].items()
        }
        miss = [i for i in panel["selections"]["protected"] if not valid[i]]
        scores[key]["lost"] = [[i, float(widths[i])] for i in miss]
        if energy == 50:
            for name in ("tight", "wide"):
                scores[key][name] = [
                    sum(
                        r["data"][f"{name}_low"]
                        <= float(y)
                        <= r["data"][f"{name}_high"]
                        for r, y in zip(rows, values)
                    ),
                    len(rows),
                ]
        if energy == 54.4:
            i = next(
                i
                for i, r in enumerate(rows)
                if r["angle"] == 140 and r["panel"] == "2s/2p"
            )
            scores[key]["ratio140"] = [float(values[i]), float(widths[i])]
        if key == "34@100":
            scores[key]["training_loss"] = float(widths @ widths)
    return scores


def totals(scores, energies, group):
    pairs = [s[group] for k, s in scores.items() if float(k.split("@")[1]) in energies]
    return [sum(c) for c in zip(*pairs, strict=True)]


def screen(panels, family):
    result = []
    for donor in DONORS:
        fit = training(panels, donor)
        for multiple, spread in law.choices(law.SCALES[family]):
            for sign in (1,) if family == "threshold" else (-1, 1):
                values = law.probabilities(
                    law.SCALES[family], multiple, spread, fit, sign, ENERGIES
                )
                g = {f"{e:g}": float(p) for e, p in zip(ENERGIES, values, strict=True)}
                scores = score(panels, donor, g)
                result.append(
                    dict(
                        donor=donor,
                        multiple=multiple,
                        spread=spread,
                        sign=sign,
                        training_optimum=fit,
                        fractions=g,
                        panels=scores,
                        central=totals(scores, (50.0, 54.4), "protected"),
                        protected=totals(scores, ENERGIES, "protected"),
                        williams_reference=totals(scores, (54.4,), "reference"),
                    )
                )
    return result


def continuous(panels):
    result = {}
    for donor in DONORS:
        fit = training(panels, donor)
        bands = {}
        for key, panel in panels.items():
            w = panel["donors"][donor]["windows"]["protected"]
            e = float(key.split("@")[1])
            lo, hi = bands.get(e, (0.0, 1.0))
            a, b = w["bounds"]
            bands[e] = (max(lo, a), min(hi, b)) if w["feasible"] else (1.0, 0.0)
        records = []
        for sign in (-1, 1):
            for name, energies in (
                ("primary", (50.0, 54.4, 100.0)),
                ("all", tuple(bands)),
            ):
                chosen = {e: bands[e] for e in energies}
                windows = law.delay_windows(chosen, fit, sign, 10.0)
                for low, high in windows:
                    midpoint = (low + high) / 2
                    for energy, (a, b) in chosen.items():
                        g = (
                            1
                            - np.cos(
                                sign * np.arccos(1 - 2 * fit)
                                + (energy - 100) * midpoint / law.HBAR_EV_FS
                            )
                        ) / 2
                        if not a - 1e-12 <= g <= b + 1e-12:
                            raise ArithmeticError(
                                "Delay witness failed its detector band"
                            )
                records.append(dict(sign=sign, gate=name, windows_fs=windows))
        result[donor] = dict(
            bands={f"{e:g}": b for e, b in bands.items()},
            training_fraction=fit,
            records=records,
        )
    return result


def run(family):
    packets, hashes = parents("hydrogen-encounter-fractions")
    ((_, files),) = packets
    panels = files["encounter-fractions.json"]["panels"]
    if family == "delay-windows":
        result = dict(continuous=continuous(panels))
    else:
        result = dict(trials=screen(panels, family))
    evidence("encounter-spectrum", dict(family=family, inputs=hashes, **result))
    verdict("diagnostic")


if __name__ == "__main__":
    run(sys.argv[1])
