"""Compare the time response of rubidium to two tungsten-source measurements."""

import json
import os
import sys

from foundations.five_dimensional_model.clock_and_fall.ring.timing.return_phases import (
    experiment,
)
from foundations.five_dimensional_model.clock_and_fall.ring.timing.return_controls import (
    controls,
)
from .science import evidence, verdict


if __name__ == "__main__":
    if sys.argv[1] == "curvature":
        from .parallel_reductions import parents
        from foundations.five_dimensional_model.clock_and_fall.ring.timing.return_validation import (
            validate,
        )

        packets, hashes = parents("rubidium-phase-oscillator")
        if {p["damping"] for p, _ in packets} != {25, 50, 100}:
            raise ValueError("Require the three fine runs with surviving examples.")
        name, result = "rubidium-return-validation", validate(packets, sys.argv[2])
        result["parent_evidence_sha256"] = hashes
    elif sys.argv[1] == "stanford":
        name, result = "stanford-return-controls", controls(sys.argv[2])
    elif sys.argv[1] == "oscillator":
        from foundations.five_dimensional_model.clock_and_fall.ring.timing.phase_oscillator import (
            sweep,
        )

        name, result = "rubidium-phase-oscillator", sweep(*sys.argv[2:])
    else:
        name, result = "rubidium-phase-return", experiment(*sys.argv[1:])
    if "RIP_WORK" in os.environ:
        evidence(name, result)
        verdict("diagnostic")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
