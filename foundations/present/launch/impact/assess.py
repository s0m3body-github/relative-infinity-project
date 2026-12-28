"""Definitions shared by independent implementations and the archived replays."""
from math import isfinite, sqrt
from statistics import mean
from pathlib import Path
import tempfile
import subprocess

HERE = Path(__file__).parent
TARGET = ((145, 177), (108, 144), (-60, -34))


def bounds(values, sign):
    return all(a <= sign*x <= b for x, (a, b) in zip(values, TARGET, strict=True))


def residual(v, width, rate, delta):
    return delta + rate*width*v/(1-v*v)


def decide(fits):
    """Only triples of contour fits enter the passive inference."""
    if len(fits) != 3 or any(f is None for f in fits):
        return "abstain"
    for v, w, rate, delta in fits:
        if not (abs(v) < 1 and w > 0 and rate > 0 and
                abs(residual(v, w, rate, delta)) <= 2e-5):
            return "abstain"
    if all(f[0] > 1e-5 for f in fits):
        return "right"
    if all(f[0] < -1e-5 for f in fits):
        return "left"
    return "abstain"


def difference(new, old):
    error = 0.
    for a, b in zip(new, old, strict=True):
        if a[0] != b[0]:
            raise ValueError("record type")
        for x, y in zip(a[1:], b[1:], strict=True):
            if not (isfinite(x) and isfinite(y)):
                raise ValueError("nonfinite reading")
            error = max(abs(x-y), error)
    return error


def binary(source, args, folder=None):
    """Private build directory per trial. No binaries enter the source archive."""
    target = HERE/source
    base = Path("build/impact")
    base.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=base) as tmp:
        exe = Path(tmp)/"trial"
        subprocess.run(["g++", "-std=c++17", "-O3", "-march=native", "-fopenmp-simd",
                        str(target), "-o", str(exe)], check=True)
        return subprocess.check_output([str(exe.resolve()), *map(str,args)],
                                       cwd=folder, text=True)


def flashes(records):
    _, method, n, d, v, rate = records[0]
    hits = records[1:]
    if [r[1] for r in hits] != list(range(84, 105)) or any(
            t[0] != "H" or not 0 < t[2] < t[3] or abs(t[4]-t[3]+t[2]) > 1e-9 for t in hits):
        raise ValueError("flashes")
    return dict(v=v, rate=rate, gap=mean(t[4] for t in hits),
                offset=mean(t[5] for t in hits), rms=sqrt(mean(t[6]**2 for t in hits)),
                worst=max(abs(t[6]) for t in hits))


def summary(rows, time=208):
    f = [z for z in rows if z[0]=="F" and z[1]==time]
    c = [z for z in rows if z[0]=="C" and z[1]==time]
    if [z[2] for z in f] != [.1,.075,.05] or [z[2] for z in c] != [8,12,16]:
        raise ValueError("incomplete window")
    fits = [(z[3],z[5],z[6],z[7]) for z in f]
    if any(abs(residual(*v)-z[8]) > 1e-10 for v, z in zip(fits, f)):
        raise ValueError("phase arithmetic")
    return dict(decision=decide(fits), velocities=[z[3]*1e6 for z in f],
                residual=[z[8] for z in f], local=[c[1][k]*1e6 for k in (3,4,5,7,8)],
                values=[f[0][3]*1e6, f[2][3]*1e6, c[1][5]*1e6])
