"""Perturb only the inverse hyperbolic sine in the two finite-cylinder integrations."""
from decimal import Decimal, localcontext
import json
from math import asinh, copysign, log, log1p, sqrt, ulp
from pathlib import Path
import platform
import sys

from .data import sha
from .phase_arithmetic import CASES, digest
from .science import evidence, verdict

METHODS = ("native", "split", "one-log", "one-log1p")
PREFIX = 1024


def split(x):
    a = abs(x)
    # The sampled cylinder radii are finite and nonzero. Use a cancellation-free
    # small-argument form and a rearrangement of sqrt(1+a*a) for larger arguments.
    if a < 2**-28:
        return x
    h = sqrt(1+a*a)
    y = log(2*a+1/(a+h)) if a > 2 else log1p(a+a*a/(1+h))
    return copysign(y, x)


def one_log(x):
    # Accuracy control near zero. The initial addition can lose small increments.
    return copysign(log(abs(x)+sqrt(1+x*x)), x)


def one_log1p(x):
    return copysign(log1p(abs(x)+x*x/(1+sqrt(1+x*x))), x)


def trial(case, method):
    from simulator.lab.catalogue import ROOT, SPECS, read, verify_pin
    from simulator.lab.providers import routes
    if case == CASES[-1]:
        from foundations.five_dimensional_model.clock_and_fall.ring.timing import trajectories as kernel
    else:
        from gravity.tungsten_phase import action as kernel

    fn = dict(zip(METHODS, (asinh, split, one_log, one_log1p), strict=True))[method]
    prefix = []

    def trace(x):
        prefix.append([x.hex(), asinh(x).hex()])
        if len(prefix) == PREFIX:
            kernel.asinh = fn
        return fn(x)

    if kernel.asinh is not asinh:
        raise ValueError("Unexpected provider")
    kernel.asinh = trace
    try:
        report = routes("ideal")[case].evaluate()
    finally:
        kernel.asinh = asinh
    if len(prefix) != PREFIX:
        raise ValueError("Missing source calls")
    frozen = read(SPECS/"register.json")
    archive = read(verify_pin(ROOT, frozen["case_reports"], frozen["case_reports_sha256"]))
    known = {r["digests"][case]: r["reports"] for r in archive.values() if r["preparation"] == "ideal"}
    key = digest(report)
    return dict(case=case, method=method, libc=platform.libc_ver(), python=platform.python_version(),
                digest=key, matched_ideal_archive=known.get(key), prefix=prefix,
                candidate=report["status"], reference=report["standard"]["status"],
                signed=report["comparison"]["points"][0]["hajduch_minus_observed"])


def witness(streams):
    for i, calls in enumerate(zip(*streams, strict=True)):
        if len({x for x, _ in calls}) != 1:
            return dict(index=i, different_input=True)
        if len({y for _, y in calls}) != 1:
            x = float.fromhex(calls[0][0])
            ys = [float.fromhex(y) for _, y in calls]
            with localcontext() as ctx:
                ctx.prec = 70
                z = Decimal.from_float(abs(x))
                value = (z+(1+z*z).sqrt()).ln()
            return dict(index=i, x=x.hex(), native=[y.hex() for y in ys],
                        rounded_70_digits=copysign(float(value), x).hex(),
                        spread_in_ulps=(max(ys)-min(ys))/ulp(ys[0]))
    return None


def reduce():
    from .parallel_reductions import parents
    packets, inputs = parents("phase-kernel-run")
    records = [json.loads((Path("/parents")/(key+".json")).read_bytes())["run"] for key in inputs]
    jobs = {r["parameters"]["part"]: r["id"] for r in records}
    runs, traces = {}, {}
    for params, files in packets:
        row = files["kernel.json"]
        case, method = row["case"], row["method"]
        if params["part"] != case+"--"+method:
            raise ValueError("Mismatched kernel trial")
        prefix = row.pop("prefix")
        row.update(sampled=len(prefix), native_prefix_digest=digest(prefix), input=jobs[params["part"]])
        traces.setdefault(case, {})[method] = prefix
        runs.setdefault(case, {})[method] = row
    if set(runs) != set(CASES) or any(set(group) != set(METHODS) for group in runs.values()):
        raise ValueError("Missing source or operation")
    flags, first = [], {}
    for case, group in runs.items():
        first[case] = witness([traces[case][k] for k in METHODS])
        if len({(r["candidate"], r["reference"]) for r in group.values()}) != 1:
            flags.append(case+" verdict")
        if len({r["matched_ideal_archive"] for r in group.values()}-{None}) != 2:
            flags.append(case+" incomplete archive pair")
    files = [Path(__file__), Path("rip_queue/phase_arithmetic.py"), Path("simulator/evidence.py"),
             Path("gravity/tungsten_phase/action.py"),
             Path("foundations/five_dimensional_model/clock_and_fall/ring/timing/trajectories.py")]
    return dict(inputs=inputs, results=runs, flags=flags, prefix_order=METHODS, witnesses=first,
                revision=records[0]["revision"], evidence_mode="fresh_provider_replay",
                sources={str(p.resolve().relative_to(Path.cwd())): sha(p) for p in files})


if __name__ == "__main__":
    if len(sys.argv) > 1:
        evidence("kernel", trial(*sys.argv[1].split("--")))
        verdict("diagnostic")
    else:
        result = reduce()
        evidence("summary", result)
        verdict("gap" if result["flags"] else "diagnostic")
