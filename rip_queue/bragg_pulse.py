"""Run finite-pulse phase and preparation replays."""

import json
import os
import sys

from .science import evidence, verdict


def replay(args):
    if args[0] == "optics":
        from foundations.five_dimensional_model.clock_and_fall.ring.timing.cheinet import (
            score,
        )

        return "cesium-step", score()
    if args[0] == "gate":
        from foundations.five_dimensional_model.clock_and_fall.ring.timing.bragg_checks import (
            middle_gate,
        )

        return "middle-pulse", middle_gate(int(args[1]), args[2])
    if args[0] == "placement":
        from foundations.five_dimensional_model.clock_and_fall.ring.timing.bragg_checks import (
            common_position,
        )

        return "shared-position", common_position(
            args[1], int(args[2]), int(args[3]), args[4]
        )
    from foundations.five_dimensional_model.clock_and_fall.ring.timing.bragg_paths import (
        study,
    )

    return "bragg-pulse", study(args[0], int(args[1]), args[2])


if __name__ == "__main__":
    name, result = replay(sys.argv[1:])
    if "RIP_WORK" in os.environ:
        evidence(name, result)
        verdict("diagnostic")
    else:
        print(json.dumps(result, allow_nan=False))
