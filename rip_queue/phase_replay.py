"""Check both historical archives on a common arithmetic convention, leaving live physics unchanged."""
import json
from pathlib import Path
import platform
import subprocess
import sys
from unittest.mock import patch

from simulator.lab.catalogue import ROOT, SPECS, read, verify_pin
from simulator.lab.validation import compare_reports, replay_register

from .data import sha
from .phase_arithmetic import CASES
from .phase_kernel import split
from .science import evidence, verdict

FULL = [p+"--"+m for m in ("native", "split") for p in ("ideal", "stage-survival")]
PARTS = [*FULL, *CASES]


def archive():
    contract = read(SPECS/"register.json")
    return read(verify_pin(ROOT, contract["case_reports"], contract["case_reports_sha256"]))


def run(part):
    if part in FULL:
        prep, method = part.split("--")
        if method == "split":
            from gravity.tungsten_phase import action
            from foundations.five_dimensional_model.clock_and_fall.ring.timing import trajectories
            with patch.object(action, "asinh", split), patch.object(trajectories, "asinh", split):
                trial = replay_register(prep)
        else:
            trial = replay_register(prep)
        checked = compare_reports(prep, trial["report_sha256"], trial["by_case"])
        return dict(preparation=prep, method=method, cases=trial["cases"], scores=trial["scores"],
                    readings=trial["observations"], digests=trial["by_case"], **checked)
    if part not in CASES:
        raise ValueError(part)
    # A new process per arm prevents cached integrals from crossing treatments.
    result = {}
    for mode in ("native", "split"):
        cmd = [sys.executable, "-m", "rip_queue.phase_replay", part, mode]
        result[mode] = json.loads(subprocess.check_output(cmd))
    return result


def compare():
    from .parallel_reductions import parents
    packets, inputs = parents("phase-replay-run")
    runs = {param["part"]: files["check.json"] for param, files in packets}
    if set(runs) != set(PARTS):
        raise ValueError("Incomplete arithmetic comparison")
    known = archive()
    flags, families = [], {}
    for key in FULL:
        result = runs[key]["trial"]
        a, = [v for v in known.values() if v["reports"] == result["report_sha256"]]
        if result.pop("digests") != a["digests"] or result["preparation"] != a["preparation"]:
            raise ValueError("Changed case or archive")
        result["archive_python"] = a["python"]
        families[key] = a["host"]
        if result["method"] == "split" and a["host"] != "brain":
            flags.append(key+" unmatched split prediction")
    for key in CASES:
        a, b = [runs[key]["trial"][m] for m in ("native", "split")]
        if (not a["matched_ideal_archive"] or not b["matched_ideal_archive"]
                or (a["reference"], a["candidate"]) != (b["reference"], b["candidate"])):
            flags.append(key+" incomplete control")
        if b["digest"] != next(v["digests"][key] for v in known.values()
                               if v["preparation"] == "ideal" and v["host"] == "brain"):
            flags.append(key+" unexpected split digest")
    parents_data = [read(Path("/parents")/(key+".json"))["run"] for key in inputs]
    files = [Path(__file__), Path("rip_queue/phase_kernel.py"), Path("rip_queue/phase_arithmetic.py"),
             Path("simulator/evidence.py"), Path("simulator/lab/validation.py"),
             Path("gravity/tungsten_phase/action.py"),
             Path("foundations/five_dimensional_model/clock_and_fall/ring/timing/trajectories.py")]
    return dict(inputs=inputs, results=runs, flags=flags, archive_families=families,
                revision=parents_data[0]["revision"], evidence_mode="fresh_provider_replay",
                sources={str(p.resolve().relative_to(Path.cwd())): sha(p) for p in files})


if __name__ == "__main__":
    if len(sys.argv) == 3:
        from .phase_kernel import trial
        row = trial(*sys.argv[1:])
        row.pop("prefix")
        print(json.dumps(row, allow_nan=False))
    elif len(sys.argv) == 2:
        evidence("check", dict(libc=platform.libc_ver(), python=platform.python_version(),
                               trial=run(sys.argv[1])))
        verdict("diagnostic")
    else:
        result = compare()
        evidence("summary", result)
        verdict("gap" if result["flags"] else "diagnostic")
