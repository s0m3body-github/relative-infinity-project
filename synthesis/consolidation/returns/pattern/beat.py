"""Separate temporal diagnostic after the spatial count. No detector rescoring."""
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from ...shear.summarize import collect
from . import outgoing as o
from .review import read, HERE

CASES = {"merged": (15, 11, "0"), "linear": (15, 11, "linear"), "single": (15, 0, "0")}
MESH = dict(low=16, middle=32, high=64)
GRID = dict(case=list(CASES), mesh=list(MESH))
TIMES = np.arange(800, 1601)


def archive():
    return dict(code=sha(Path(__file__)), field=o.archive(), forecast=sha(HERE/"forecast.json"))


def run(case, mesh):
    sep, phase, law = CASES[case]
    n = MESH[mesh]
    x = o.g.m.grid(n, 1640)
    z = o.start(x, n, sep, phase)
    y = []
    now = 0
    for tick in TIMES:
        t = int(tick)
        o.advance(z, n, law, (t-now)*n, (now+sep+4)*n+1)
        now = t
        mid = z.shape[1]//2
        y.append(z[:, mid-4*n:mid+4*n+1:n].ravel())
    a = np.array(y)
    return dict(parameters=dict(case=case, mesh=mesh), inputs=archive(),
                charge_error=float(np.sum(abs(z)**2)/n-2.4), real=a.real.tolist(), imag=a.imag.tolist())


def project(t, y, frequencies):
    signals = np.exp(-1j*np.outer(t, frequencies))
    train = t < 1200
    coeff = np.linalg.lstsq(signals[train], y[train], rcond=None)[0]
    error = signals @ coeff-y
    def relative(mask):
        return float(np.linalg.norm(error[mask])/np.linalg.norm(y[mask]))
    return dict(train=relative(train), held_out=relative(~train),
                amplitudes=np.linalg.norm(coeff, axis=1).tolist())


def evaluate():
    source = archive()
    rows, hashes = collect("recurring-beat-run", GRID, lambda r:r["inputs"] == source)
    roots = read("forecast")["groups"]
    w1, w2 = sorted(r["centre_rate"] for r in roots["15/11"]["predicted"])
    w0 = min(roots["15/0"]["predicted"], key=lambda r:abs(r["velocity"]))["centre_rate"]
    groups, flags = {}, []
    for (case, mesh), row in rows.items():
        key = case+"/"+mesh
        y = np.array(row["real"])+1j*np.array(row["imag"])
        if y.shape != (801, 18) or abs(row["charge_error"]) > 1e-7:
            flags.append(key)
        # Keep the same candidate frequencies on the matched linear control.
        # For the single-centre control add a decoy with the same frequency offset.
        a = w0 if case == "single" else w1
        b = a+(w2-w1)
        out = {}
        for label, z in (("array", y), ("centre", y[:, [4, 13]])):
            out[label] = {name:project(TIMES, z, rates) for name, rates in
                          (("first",[a]), ("second",[b]), ("both",[a,b]))}
        groups[key] = dict(rates=[a, b], charge_error=row["charge_error"], fits=out)
    return dict(archive=source, inputs=hashes, groups=groups, flags=flags,
                prediction_period=float(2*np.pi/(w2-w1)), changes_spatial_score=False)


if __name__ == "__main__":
    if len(sys.argv) == 1:
        evidence("summary", evaluate())
    else:
        evidence("reading", run(*sys.argv[1:]))
    verdict("diagnostic")
