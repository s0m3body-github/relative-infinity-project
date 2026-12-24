"""Repeat the S2 comparison on paired noise draws, keeping every calibration separate."""

import sys
import numpy as np
from scipy.stats import binomtest
from gravity.orbits.s2_redshift import joint
from gravity.orbits.s2_redshift.centre import field, orbits as old
from rip_queue.science import evidence, verdict
from rip_queue.parallel_reductions import parents

OFFSET, SIZE = 4096, 32
CASES = {
    k: {"primary": 128, "flagged": 256, "correlated": 32}.get(k, 8) for k in joint.CASES
}
DESIGN = {law: CASES for law in ("harmonic", "exp", "gr")}
DESIGN["omitted"] = {"primary": 256}


def mc(score):
    n = score["n_score"]
    k = round(score["tail"] * (n + 1) - 1)
    bounds = binomtest(k, n).proportion_ci(confidence_level=0.95)
    return dict(
        exceedances=k, n=n, tail=score["tail"], conditional95=list(map(float, bounds))
    )


def panel(law, case, packets):
    n = DESIGN[law][case]
    out = old.reduce_panel(law, case, packets, size=SIZE, blocks=n, offset=OFFSET)
    if out["scored"]:
        err = np.array(
            [
                v["error"]
                for p, f in sorted(packets, key=lambda x: x[0]["block"])
                for v in f["fit.json"]["draws"]
            ]
        )
        signed = np.array(out["signed"])
        reverse = joint.scores(signed, err[::-1])
        out["precision"] = {
            k: dict(frozen=mc(out["score"][k]), reverse=mc(reverse[k]))
            for k in ("joint", "astrometry", "spectra")
        }
        # Deterministic stress tests, correlated with the primary split.
        rng = np.random.default_rng(20261216)
        out["permutations"] = [
            joint.scores(signed, rng.permutation(err))["joint"]["tail"]
            for _ in range(64)
        ]
    return out


def combine(law, packets):
    panels = {}
    for p, f in packets:
        a = f["panel.json"]
        if p != dict(case=a["case"], law=law) or a["law"] != law or a["case"] in panels:
            raise ValueError("Inconsistent panels")
        panels[a["case"]] = {k: v for k, v in a.items() if k != "inputs"}
    if set(panels) != set(DESIGN[law]):
        raise ValueError("Incomplete panel set")
    static = None if law == "omitted" else field.controls(law)
    return dict(
        law=law,
        panels=panels,
        static=static,
        unscored=[k for k, v in panels.items() if not v["scored"]],
        s2_primary=panels["primary"]["passed"],
        both_shadow=(
            None if static is None else all(x["inside"] for x in static["shadow"])
        ),
    )


def main(action, law, *args):
    if action == "fit":
        case, i = args
        if not 0 <= int(i) - OFFSET < DESIGN[law][case]:
            raise ValueError("Unknown resampling block")
        evidence("fit", old.batch(law, case, int(i), size=SIZE))
        verdict("diagnostic")
    elif action == "panel":
        packets, hashes = parents("grsr-orbit-fit")
        out = panel(law, *args, packets)
        evidence("panel", dict(out, inputs=hashes))
        verdict("pass" if out["passed"] else "gap")
    elif action == "score":
        packets, hashes = parents("grsr-orbit-panel")
        out = combine(law, packets)
        evidence("orbits", dict(out, inputs=hashes))
        verdict(
            "diagnostic"
            if law == "omitted"
            else (
                "pass"
                if out["s2_primary"] and not out["unscored"] and out["both_shadow"]
                else "gap"
            )
        )
    else:
        raise ValueError(action)


if __name__ == "__main__":
    main(*sys.argv[1:])
