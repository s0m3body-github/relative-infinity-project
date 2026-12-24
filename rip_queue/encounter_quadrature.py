"""Score 64 relative phase alternatives on the common 7:1 encounter."""

from itertools import product
import numpy as np
from .backward_comparison import intervals, signed
from .encounter_fractions import PANELS
from .parallel_reductions import parents
from .science import evidence, verdict


def study():
    packets, hashes = parents("hydrogen-eighth-quadratures")
    by_key = {f"{p['atom']}@{p['energy']}": f["middle-return.json"] for p, f in packets}
    if set(by_key) != PANELS:
        raise ValueError("Missing scattering energies")
    laws = {}
    for i, j in product(range(-3, 5), repeat=2):
        total = previous = williams = 0
        scores = {}
        for key, p in by_key.items():
            variants = p["variants"]

            def reading(a, b):
                n, d = (
                    7 * np.asarray(variants[f"dipole/{a}"]["counts"])
                    + np.asarray(variants[f"singlet-ground/{b}"]["counts"])
                ).T
                return n / d

            y = reading(i, j)
            ref = reading(0, 0)
            lo, hi = intervals(p["rows"])
            ok = (lo <= y) & (y <= hi)
            total += int(sum(ok[p["selections"]["protected"]]))
            if key.endswith("@54.4"):
                ids = np.array(p["selections"]["reference"])
                prior = (lo[ids] <= ref[ids]) & (ref[ids] <= hi[ids])
                previous += int(sum(ok[ids] & prior))
                williams += int(sum(ok[ids]))
            scores[key] = dict(signed=signed(p["rows"], y).tolist(), values=y.tolist())
        laws[f"{i}/{j}"] = dict(
            protected=total, old_williams=previous, williams=williams, panels=scores
        )
    base = laws["0/0"]
    if (base["protected"], base["old_williams"], base["williams"]) != (246, 108, 108):
        raise ValueError("Lost zero-phase repair or protected comparisons")
    return dict(inputs=hashes, phase_unit_degrees=45, laws=laws)


if __name__ == "__main__":
    evidence("eighth-quadratures", study())
    verdict("diagnostic")
