"""Replay the preserved Gemini, Keck, clock and companion controls."""

import subprocess
import sys
from rip_queue.science import evidence, verdict

if __name__ == "__main__":
    groups = [
        "simulator.test_" + k
        for k in (
            "j0651_quadrature",
            "j0651_secondary",
            "j0651_scale",
            "binary_delay",
            "binary_impedance",
            "binary_structure",
            "stellar_overlap",
            "eclipse_shape",
        )
    ]
    job = subprocess.run(
        [sys.executable, "-S", "-m", "unittest", *groups],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    print(job.stdout, flush=True)
    job.check_returncode()
    evidence("summary", dict(groups=groups, report=job.stdout[-700:]))
    verdict("pass")
