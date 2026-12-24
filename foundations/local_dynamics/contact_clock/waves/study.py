"""Regenerate the exact apparatus, port and finite-record calculations."""

import argparse
import itertools
import json
from fractions import Fraction as Q
from pathlib import Path

from .budget import decode, encode, gate_moments, port_gate
from .emission import counted_smooth, cut_check, reached_edge, shot


def calculate():
    near = (Q(120, 169), Q(119, 169))
    axes = {"aligned": (1, 0), "below_45": near, "above_45": near[::-1]}
    results = {}
    for name, arm in axes.items():
        results[name] = {
            source: {
                label: shot(arm, source, r)
                for label, r in (("prompt", 1), ("return", Q(-3, 5)))
            }
            for source in ("switch", "smooth")
        }
        results[name]["external"] = shot(arm, interaction="external")["normalized"]
        results[name]["counted_80_bins_128_pairs"] = {
            label: dict(zip(("value", "error_bound"), counted_smooth(arm, 80, 128, r)))
            for label, r in (("prompt", 1), ("return", Q(-3, 5)))
        }
    contrasts = [(2, Q(k - 16, 16)) for k in range(33)]
    witnesses = [gate_moments([v])[0] for v in contrasts]
    alternate = [(1, Q(1, 4)), (1, Q(-3, 4))]
    return {
        "arms": results,
        "edge_in_gate": reached_edge(3, 6, 1, 2),
        "matching_cuts": {n: cut_check(n) for n in (1, 2, 4, 8, 16, 32)},
        "fixed_gate": {
            "max_six_bit_error": Q(1, 64),
            "witnesses": len(witnesses),
            "witness_spacing": min(b - a for a, b in itertools.pairwise(witnesses)),
            "endpoint_decodes": [decode(encode(v)) for v in (-1, 1)],
            "two_histories_prompt": [port_gate([(2, 0)], 1), port_gate(alternate, 1)],
            "two_histories_return": [
                port_gate([(2, 0)], Q(-3, 5)),
                port_gate(alternate, Q(-3, 5)),
            ],
        },
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    output = json.dumps(calculate(), indent=2, default=str) + "\n"
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(output)
    else:
        print(output, end="")
