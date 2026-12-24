"""Blind 30 eV source comparison for the archived threshold and clock alternatives."""

import sys
from quantum.electron_current.collision_light.response.distorted_return import grafe30
from .encounter_fractions import DONORS
from .parallel_reductions import parents
from .science import evidence, verdict


def grade(values, rows, line_range=None):
    rows_out = []
    for i, (y, r) in enumerate(zip(values, rows, strict=True)):
        low, high = (y, y) if line_range is None else line_range[i]
        obs = r["observed"]
        signed = (y - obs) / (r["upper"] - obs if y >= obs else obs - r["lower"])
        rows_out.append(
            dict(
                angle=r["angle_deg"],
                predicted=y,
                signed_plotted_widths=signed,
                inside=r["lower"] <= y <= r["upper"],
                certain_inside=r["lower_inner"] <= low <= high <= r["upper_inner"],
                certain_outside=high < r["lower_outer"] or low > r["upper_outer"],
            )
        )
    return dict(
        passed=sum(bool(r["inside"]) for r in rows_out),
        certain_inside=sum(bool(r["certain_inside"]) for r in rows_out),
        certain_outside=sum(bool(r["certain_outside"]) for r in rows_out),
        rows=rows_out,
    )


def run(atom, energy=30):
    if energy not in (30, 40):
        raise ValueError("Expected a blind 30 or 40 eV beam")
    recipes = (
        "hydrogen-forecast-curves",
        "hydrogen-forecast-replay",
        "hydrogen-encounter-spectrum",
        "hydrogen-encounter-threshold",
    )

    def group(p):
        return "forecast" if "atom" in p else "clock" if "family" in p else "threshold"

    packets, hashes = parents(recipes, revision_group=group)
    curves = {}
    clock = []
    gates = {}
    for p, files in packets:
        if "atom" in p:
            a = files["forecast-curves.json"]
            if p["atom"] != atom or a["atom"] != int(atom):
                raise ValueError("Wrong atom")
            curves[a["energy"]] = a
        elif "family" in p:
            if p["family"] != "lyman-alpha":
                raise ValueError("Wrong clock")
            clock = files["encounter-spectrum.json"]["trials"]
        else:
            gates[p["kind"], p["ell"]] = files["encounter-threshold.json"]["trials"]
    if (
        set(curves) != {float(energy), 50.0}
        or curves[50.0]["replay_error"] > 1e-9
        or len(clock) != 36
        or set(gates)
        != {
            (k, l)
            for k in ("competition", "absorption", "centrifugal")
            for l in range(3)
        }
    ):
        raise ValueError(
            "Blind wave forecast, 50 eV control or frozen alternatives are incomplete"
        )
    c = curves[energy]
    rows = grafe30.readings() if energy == 30 else []
    ids = (
        [c["angles"].index(r["angle_deg"]) for r in rows]
        if rows
        else range(len(c["angles"]))
    )
    if c["units"] != "a0^2/sr" or c["columns"] != ["two_s", "two_p", "excitation"]:
        raise ValueError("Incompatible absolute detector")

    def projection(donor, fraction):
        return [
            float(
                (1 - fraction) * c["bare"][i][2] + fraction * c["active"][donor][i][2]
            )
            for i in ids
        ]

    forecasts = {"bare": projection("ground", 0.0)}
    for d in DONORS:
        forecasts["active/" + d] = projection(d, 1.0)
    for t in clock:
        if t["central"] == [160, 160]:
            name = "clock/" + t["donor"]
            forecasts[name] = projection(t["donor"], t["fractions"][str(energy)])
    for (kind, ell), trials in gates.items():
        for t in trials:
            if t["protected"] == [246, 246]:
                name = f"{kind}/{ell}/{t['radius']:.8g}/{t['donor']}/{t['sign']}"
                forecasts[name] = projection(t["donor"], t["fractions"][str(energy)])
    if len(forecasts) != 14:
        raise ValueError("Unexpected number of previously screened forecasts")
    if energy == 40:
        evidence(
            "blind-40",
            dict(
                inputs=hashes,
                atom=atom,
                angles=c["angles"],
                units=c["units"],
                summed_excitation=forecasts,
            ),
        )
        verdict("diagnostic")
        return
    forecasts = {name: grade(values, rows) for name, values in forecasts.items()}
    references = {
        n: grade(
            [r[n] for r in rows], rows, [(r[n + "_low"], r[n + "_high"]) for r in rows]
        )
        for n in ("pecs", "ccc")
    }
    evidence(
        "grafe-30",
        dict(
            inputs=hashes,
            atom=atom,
            measurements=rows,
            forecasts=forecasts,
            references=references,
        ),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 30)
