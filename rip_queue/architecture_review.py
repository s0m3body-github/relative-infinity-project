"""Scheduler adapter. Only this outer layer reads jobs or writes queue receipts."""
import json
from pathlib import Path
import platform
import subprocess
import sys
import unittest

from .data import sha
from .science import evidence, verdict

PARTS = {"policy", "portable", "impact", "study-tests", "interventions"}
MOVING = "quantum.electron_current.radiation.moving"


def portable(*args):
    return json.loads(subprocess.check_output([sys.executable, "-S", "-m", "simulator.lab", *args]))


def run(part):
    if part == "policy":
        return portable("lint")
    if part == "portable":
        return portable("verify")
    if part == "interventions":
        from simulator.lab.catalogue import load
        from simulator.lab.interventions import equivalences, intervene
        lab = load()
        return dict(widths=intervene(lab, "second-width"),
                    uniform=intervene(lab, "boost-vertex", "uniform-lab"),
                    adverse=intervene(lab, "boost-vertex", "lab-vertex"),
                    frozen=intervene(lab, "volume-contact"),
                    conversion=intervene(lab, "scale-conversion.v2", "fixed-conversion.v2"),
                    ruler=intervene(lab, "radial-inverse.v3", "radial-harmonic.v3"),
                    transverse=intervene(lab, "minimal-scalar-stress.v4", "improved-scalar-stress.v4"),
                    equivalences=equivalences(lab))
    if part == "impact":
        probe = "simulator/lab/index.py"
        report = portable("plan", "scalar-pole", "simulator/lab/models.py", "second-width", probe,
                          "quantum/electron_current/radiation/moving/transport/precision.py")
        expected = {"emitter-ring.v1", "emitter-transport.v1", "emitter-angle.v1", "emitter-metric.v1",
                    "emitter-stability.v1", "emitter-frame.v1", "emitter-stress.v1",
                    "emitter-splitting.v1", "emitter-interval.v1", "emitter-pitch.v1",
                    "bound-interval.v1", "bound-beat.v1", "bound-fall.v1", "bound-source.v1",
                    "transverse-stress.v1", "bound-receiver.v1", "bound-refine.v1",
                    "maxwell-clock.v1", "maxwell-pitch.v1", "bound-dressing.v1", "bound-components.v1",
                    "interval-readout.v1", "interval-switch.v1", "internal-transfer.v1",
                    "scale-medium.v1", "scale-direction.v1", "scale-doublet.v1", "scale-odd.v1",
                    "scale-plane.v1", "scale-arrival.v1", "scale-wait.v1", "scale-cavity.v1",
                    "scale-recoil.v1", "scale-flow.v1", "scale-fringe.v1", "scale-resolution.v1",
                    "scale-chain.v1", "scale-pump.v1", "scale-uniform.v1", "scale-uniform.v2",
                    "scale-copies.v1", "scale-transfer.v1", "scale-transfer.v2"}
        if (report["unmapped"] or set(report["scientific"]["experiments"]) != expected
                or probe not in report["software_mapped"]
                or probe not in report["awaiting_scientific_classification"]
                or set(report["scientific"]["measurements"]) !=
                {"hydrogen-extra-width", "helium-ion-extra-width"}):
            raise ValueError(report)
        return report
    if part == "study-tests":
        names = [MOVING+".test_"+s for s in ("ring", "current", "flight")]
        names.extend(MOVING+".transport.test_"+s for s in ("transport", "stability", "transfer"))
        names.extend(MOVING+".transport.stress.test_"+s for s in ("stress", "ring", "edges", "pitch", "metric"))
        names.extend(MOVING+".transport.stress.clock.test_"+s
                     for s in ("clock", "fall", "interval", "source"))
        names.extend(["gravity.orbits.radial.test_exterior", "repo.publication.clock_case.test_case"])
        names.append(MOVING+".transport.stress.transverse.test_response")
        names.extend(MOVING+".transport.stress.transverse.maxwell.test_"+s
                     for s in ("maxwell", "refine"))
        names.extend(MOVING+".transport.stress.clock.dressing.test_"+s
                     for s in ("contact", "components", "readout", "switch"))
        names.extend(MOVING+".transport.stress.clock.collective.test_"+s
                     for s in ("internal", "medium", "direction", "doublet"))
        names.extend(MOVING+".transport.stress.clock.collective.signals.test_"+s
                     for s in ("odd", "plane", "arrival", "wait"))
        names.extend(MOVING+".transport.stress.clock.collective.cavity.test_"+s
                     for s in ("cavity", "recoil", "flow", "fringe", "resolution"))
        names.extend(MOVING+".transport.stress.clock.collective.local.test_"+s
                     for s in ("chain", "pump", "uniform", "copies", "transfer"))
        names.extend(MOVING+".transport.stress.clock.response.test_"+s
                     for s in ("response", "refinement"))
        suite = unittest.defaultTestLoader.loadTestsFromNames(names)
        result = unittest.TextTestRunner().run(suite)
        if not result.wasSuccessful() or result.skipped or not result.testsRun:
            raise ValueError("Incomplete domain tests")
        return dict(tests=result.testsRun, modules=names)
    raise ValueError(part)


def collect():
    from .parallel_reductions import parents
    from simulator.lab.catalogue import ROOT, SPECS, load, read
    from simulator.lab.validation import check_register, compare_reports

    packets, inputs = parents(("simulator-tests", "measurement-replay", "parity-register",
                               "architecture-check"))
    extras = {params["part"]: files["check.json"] for params, files in packets if "part" in params}
    if set(extras) != PARTS or len(packets) != 5 + len(PARTS):
        raise ValueError("Missing or duplicate review inputs")
    contract = read(SPECS/"register.json")
    baseline = read(ROOT/contract["priorities"])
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
            digests = {r["case"]: r["report_sha256"] for r in sample["readings"]}
            measurements[prep] = dict(evidence_mode="fresh_provider_replay",
                                      **check_register(prep, sample["readings"]),
                                      **compare_reports(prep, sample["report_sha256"], digests))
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
    sources = [Path(__file__), Path("rip_queue/science.py"), Path("simulator/evidence.py"),
               Path("simulator/__main__.py"), Path("simulator/test_hoi.py"),
               *Path("simulator/lab/issued").glob("*.zip"), *Path("simulator/lab").rglob("*.py"),
               *Path("simulator/lab/specs").glob("*.json")]
    return dict(inputs=inputs, python=platform.python_version(), environment=environments.pop(),
                revision=receipts[0]["run"]["revision"],
                hosts=sorted({r["run"]["execution_host"] for r in receipts}),
                sources={str(p.resolve().relative_to(Path.cwd())): sha(p) for p in sources},
                simulator_tests=suite["tests"], study_tests=extras["study-tests"],
                policy=extras["policy"], impact=extras["impact"]["coverage"],
                classification={k: extras["impact"][k] for k in ("scientifically_mapped",
                                "software_mapped", "awaiting_scientific_classification", "unmapped")},
                interventions=extras["interventions"],
                experiments=extras["portable"], measurements=measurements, priorities=priorities)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        evidence("check", run(sys.argv[1]))
        verdict("diagnostic")
    else:
        report = collect()
        evidence("summary", report)
        # A changed raw report needs review even if every binary verdict survived.
        verdict("diagnostic" if all(m["same_report"] for m in report["measurements"].values()) else "gap")
