"""Check the first numerical split on identical phase inputs in fresh interpreter processes."""
from array import array
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
from tempfile import TemporaryDirectory

from .data import sha
from .science import evidence, verdict

CASES = ("tungsten-source-phase", "three-cloud-gravity-phase", "stanford-ring-bragg-narrow")
MODES = {"native": "", "no-fma": "-FMA,-FMA4", "scalar": "-AVX,-AVX2,-FMA,-FMA4"}
LIMIT = 65536


def digest(obj):
    normalized = json.loads(json.dumps(obj, allow_nan=False))
    return sha256(json.dumps(normalized, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def capture(module, key, stream):
    fn = getattr(module, key)

    def call(x):
        stream.append(x)
        if len(stream) >= LIMIT:
            setattr(module, key, fn)
        return fn(x)

    setattr(module, key, call)


def calculate(case, directory, mode):
    from simulator.lab.providers import routes
    if case == CASES[-1]:
        from foundations.five_dimensional_model.clock_and_fall.ring.timing import trajectories, survey
        modules = (trajectories, survey)
    else:
        from gravity.tungsten_phase import action
        modules = (action,)
    observed = {}
    for module in modules:
        for key in ("cos", "sin", "asin", "asinh", "acos"):
            if hasattr(module, key):
                stream = observed[module.__name__+"."+key] = array("d")
                capture(module, key, stream)
    report = routes("ideal")[case].evaluate()
    trace = {}
    for name, stream in observed.items():
        path = Path(directory)/name
        fn = getattr(math, name.rsplit(".", 1)[-1])
        values = array("d", map(fn, stream))
        meta = dict(sampled=len(stream), inputs=sha256(stream).hexdigest(),
                    outputs=sha256(values).hexdigest())
        if mode == "native":
            path.write_bytes(stream.tobytes())
            path.with_suffix(".out."+name.split(".")[-1]).write_bytes(values.tobytes())
        else:
            # Always retest the *native arguments*, even if an earlier input diverged.
            arguments = array("d", path.read_bytes())
            y = array("d", path.with_suffix(".out."+name.split(".")[-1]).read_bytes())
            diff = 0
            for i, (x, a) in enumerate(zip(arguments, y, strict=True)):
                b = fn(x)
                if a != b:
                    if not diff:
                        meta["first"] = dict(index=i, x=x.hex(), native=a.hex(), alternate=b.hex(),
                                             ulps=abs(b-a)/math.ulp(a))
                    diff += 1
            meta["changed_at_fixed_input"] = diff
        trace[name] = meta
    print(json.dumps(dict(digest=digest(report), trace=trace, status=report["status"],
                          reference=report["standard"]["status"], libc=platform.libc_ver(),
                          python=platform.python_version()), allow_nan=False))


def probe(case):
    from simulator.lab.catalogue import ROOT, SPECS, read, verify_pin
    contract = read(SPECS/"register.json")
    archive = read(verify_pin(ROOT, contract["case_reports"], contract["case_reports_sha256"]))
    known = {r["digests"][case]: r["reports"] for r in archive.values() if r["preparation"] == "ideal"}
    if case not in CASES or len(known) != 2:
        raise ValueError("Expected two issued variants")
    results = {}
    with TemporaryDirectory() as folder:
        for mode, mask in MODES.items():
            env = os.environ.copy()
            if mask:
                env["GLIBC_TUNABLES"] = "glibc.cpu.hwcaps="+mask
            cmd = [sys.executable, "-m", "rip_queue.phase_arithmetic", case, folder, mode]
            row = json.loads(subprocess.check_output(cmd, env=env))
            row["matched_ideal_archive"] = known.get(row["digest"])
            results[mode] = row
    return dict(case=case, modes=results, evidence_mode="fresh_provider_replay",
                native_had_tunables=bool(os.environ.get("GLIBC_TUNABLES")))


def review():
    from .parallel_reductions import parents
    packets, inputs = parents("phase-arithmetic-run")
    runs, flags = {}, []
    for params, files in packets:
        row = files["phase.json"]
        case = params["case"]
        runs[case] = row
        if row["case"] != case or set(row["modes"]) != MODES.keys():
            raise ValueError("Incomplete arithmetic trial")
        variants = row["modes"].values()
        if len({(r["status"], r["reference"]) for r in variants}) != 1:
            flags.append(case+" verdict")
        if any(not r["matched_ideal_archive"] for r in variants):
            flags.append(case+" new digest")
        if len({r["digest"] for r in variants}) < 2:
            flags.append(case+" no split")
    if set(runs) != set(CASES):
        raise ValueError("Missing phase cases")
    records = [json.loads((Path("/parents")/(key+".json")).read_bytes())["run"] for key in inputs]
    sources = [Path(__file__), Path("simulator/evidence.py"), Path("gravity/tungsten_phase/action.py"),
               Path("foundations/five_dimensional_model/clock_and_fall/ring/timing/trajectories.py"),
               Path("foundations/five_dimensional_model/clock_and_fall/ring/timing/survey.py")]
    return dict(inputs=inputs, results=runs, flags=flags, switches=MODES, revision=records[0]["revision"],
                sources={str(p.resolve().relative_to(Path.cwd())): sha(p) for p in sources},
                scope="Fresh ideal reports and bounded call prefixes. The switch is process-wide.")


if __name__ == "__main__":
    if len(sys.argv) == 4:
        calculate(*sys.argv[1:])
    elif len(sys.argv) == 2:
        evidence("phase", probe(sys.argv[1]))
        verdict("diagnostic")
    else:
        report = review()
        evidence("summary", report)
        verdict("gap" if report["flags"] else "diagnostic")
