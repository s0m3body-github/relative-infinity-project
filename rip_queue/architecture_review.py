"""Scheduler adapter. Only this outer layer reads jobs or writes queue receipts."""
import json
from pathlib import Path
import platform
import subprocess
import sys
import unittest

from .data import sha
from .science import evidence, verdict

PARTS = {"policy", "portable", "impact", "study-tests"}
MOVING = "quantum.electron_current.radiation.moving"


def portable(*args):
    return json.loads(subprocess.check_output([sys.executable, "-S", "-m", "simulator.lab", *args]))


def run(part):
    if part == "policy":
        return portable("lint")
    if part == "portable":
        return portable("verify")
    if part in ("routes-ideal", "routes-stage-survival"):
        return json.loads(subprocess.check_output([
            sys.executable, "-m", "simulator.lab", "register", part.removeprefix("routes-")
        ]))
    if part == "impact":
        report = portable("plan", "scalar-pole", "simulator/lab/models.py",
                          "quantum/electron_current/radiation/moving/transport/precision.py")
        expected = {"emitter-ring.v1", "emitter-transport.v1",
                    "emitter-stability.v1", "emitter-frame.v1", "emitter-stress.v1",
                    "emitter-splitting.v1", "emitter-interval.v1", "emitter-pitch.v1"}
        if report["unmapped"] or set(report["scientific"]["experiments"]) != expected:
            raise ValueError(report)
        return report
    if part == "study-tests":
        names = [MOVING+".test_"+s for s in ("ring", "current", "flight")]
        names.extend(MOVING+".transport.test_"+s for s in ("transport", "stability", "transfer"))
        names.extend(MOVING+".transport.stress.test_"+s for s in ("stress", "ring", "edges", "pitch"))
        suite = unittest.defaultTestLoader.loadTestsFromNames(names)
        result = unittest.TextTestRunner().run(suite)
        if not result.wasSuccessful() or result.skipped or not result.testsRun:
            raise ValueError("Incomplete domain tests")
        return dict(tests=result.testsRun, modules=names)
    raise ValueError(part)


def paired(preparation, case):
    """Keep process isolation and the original measurement verdict across dispatchers."""
    if preparation not in ("ideal", "stage-survival") or case != "all":
        raise ValueError("Both dispatchers require a complete historical register")
    subprocess.run([sys.executable, "-m", "rip_queue.science", "measure", preparation, case],
                   check=True)
    evidence("check", run("routes-" + preparation))


def collect():
    from .parallel_reductions import parents
    from simulator.lab.catalogue import ROOT, SPECS, load, read
    from simulator.lab.validation import check_register

    packets, inputs = parents(("simulator-tests", "architecture-pair", "parity-register",
                               "architecture-check"))
    extras = {params["part"]: files["check.json"] for params, files in packets if "part" in params}
    if set(extras) != PARTS or len(packets) != 5 + len(PARTS):
        raise ValueError("Missing or duplicate review inputs")
    contract = read(SPECS/"register.json")
    baseline = read(ROOT/contract["priorities"])
    archived = {r["audit"]["preparation"]: r["audit"]["report_sha256"]
                for r in read(ROOT/contract["reports"]) if r["job"]["recipe"] == "measurement-replay"}
    suite = {}
    measurements = {}
    priorities = {}
    for params, files in packets:
        if not params:
            suite = files["simulator-tests.json"]
        elif "case" in params:
            sample = files["measurements.json"]
            prep = params["preparation"]
            if sample["preparation"] != prep or params["case"] != "all":
                raise ValueError("Mismatched preparation")
            alternate = files["check.json"]
            expected = {r["case"]: r["report_sha256"] for r in sample["readings"]}
            changed = [key for key, digest in expected.items() if alternate["by_case"].get(key) != digest]
            if (changed or alternate["preparation"] != prep or len(alternate["by_case"]) != len(expected)
                    or alternate["report_sha256"] != sample["report_sha256"]):
                raise ValueError(f"Different named dispatch reports for {prep} {changed}")
            measurements[prep] = dict(**check_register(prep, sample["readings"]),
                                      matched_case_digests=len(expected),
                                      report_sha256=sample["report_sha256"],
                                      same_report=sample["report_sha256"] == archived[prep])
        elif "preparation" in params:
            prep = params["preparation"]
            priorities[prep] = files["parity.json"]
            if priorities[prep] != baseline["results"][prep]["parity"]:
                raise ValueError(f"Changed reference priorities for {prep}")
    if not suite["tests"] or any(v for k, v in suite.items() if k != "tests"):
        raise ValueError("Incomplete simulator regression")
    if set(measurements) != {"ideal", "stage-survival"} or measurements.keys() != priorities.keys():
        raise ValueError("Incomplete preparation pair")
    if {r["id"] for r in extras["portable"]} != load().studies.keys():
        raise ValueError("Missing portable experiment")
    receipts = [read(Path("/parents")/(key+".json")) for key in inputs]
    environments = {r["environment"] for r in receipts}
    if len(environments) != 1:
        raise ValueError("Mixed dependency locks")
    sources = [Path(__file__), *Path("simulator/lab").rglob("*.py"),
               *Path("simulator/lab/specs").glob("*.json")]
    return dict(inputs=inputs, python=platform.python_version(), environment=environments.pop(),
                revision=receipts[0]["run"]["revision"],
                hosts=sorted({r["run"]["execution_host"] for r in receipts}),
                sources={str(p.resolve().relative_to(Path.cwd())): sha(p) for p in sources},
                simulator_tests=suite["tests"], study_tests=extras["study-tests"],
                policy=extras["policy"], impact=extras["impact"]["coverage"],
                experiments=extras["portable"], measurements=measurements, priorities=priorities)


if __name__ == "__main__":
    if sys.argv[1:2] == ["pair"]:
        paired(*sys.argv[2:])
    elif len(sys.argv) > 1:
        evidence("check", run(sys.argv[1]))
        verdict("diagnostic")
    else:
        report = collect()
        evidence("summary", report)
        # A changed raw report needs review even if every binary verdict survived.
        verdict("diagnostic" if all(m["same_report"] for m in report["measurements"].values()) else "gap")
