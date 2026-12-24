"""Resolve a full angle-integrated detector into total angular momenta."""

from math import fsum, pi
from ...readout import SPIN_WEIGHTS


def by_angular_momentum(direct, projector, blocks):
    rows = {int(k): [] for k in direct["targets"]}
    projected_born = {k: [] for k in rows}
    for J, channels in sorted(blocks.items()):
        terms = {k: [] for k in rows}
        weight = pi * (2 * J + 1) / direct["ki"] ** 2
        for (a, j, spins, first), (b, k, r, i) in zip(
            channels, projector["projected"][str(J)], strict=True
        ):
            if (a, j) != (b, k):
                raise ValueError("Mismatched partial-wave labels")
            full = complex(r, i)
            projected_born[a].append(weight * abs(full) ** 2)
            terms[a].append(
                weight
                * fsum(
                    w * abs(full + z - 1j * first) ** 2
                    for w, z in zip(SPIN_WEIGHTS, spins, strict=True)
                )
            )
        for k, values in terms.items():
            rows[k].append(fsum(values))
    return {
        f"{l+i+1}{'spd'[l]}": dict(
            partial_waves=rows[int(k)],
            unresolved_direct=projector["born_totals"][k]
            - fsum(projected_born[int(k)]),
        )
        for k, (l, i) in direct["targets"].items()
    }
