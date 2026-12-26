"""Differentiate a finite cyclic pole and compare with smaller signed fields."""
import json
from math import pi, sqrt
import numpy as np

from ...response import Zone
from ...rule import PAIR
from ...spectrum import Ring
from .study import FILES, HERE, combine, run, tests
from .interval import RATIOS, GRIDS

FIRST = HERE/"results.json"
SOURCES = FILES+[FIRST, HERE/"study.py", HERE/"test_refine.py", HERE/"refinement.md",
                 HERE/"refinement-push.json", HERE.parents[1]/"response.py"]
PITCHES = (*GRIDS, *((n, 4) for n in (144, 192, 384, 768, 1536)))
PARTS = ["tests", *RATIOS, *(f"{tag}-{n}-{j}" for tag in RATIOS for n in (96, 144)
                             for j in (99, 101))]


def transfer(tag):
    return json.loads(FIRST.read_bytes())["results"]["continuum"]["points"][tag]["closed"]["q"]


class CyclicZone(Zone):
    """Replace the infinite-volume momentum integral with the exact finite sum."""
    def __init__(self, q, n, r):
        self.h = 2*pi/(q*n)
        self.k = 2*pi*np.fft.fftfreq(n*r)/self.h
        self.w = np.full(n*r, 1/(n*r*self.h))
        self.filters = PAIR.filter(self.h*self.k)**2
        a, b = [self.leg(j, self.k) for j in (0, 1)]
        self.free = self.filters*(a+b)/(2*a*b)
        self.edge = (a+b)**2
        self.lam = 1/float(self.w@(self.free/(self.edge-PAIR.rest**2)))


def derivative(q, n, r):
    zone = CyclicZone(q, n, r)
    lam = zone.lam
    probes = []
    for weight in (1.01, .99):
        zone.lam = weight*lam
        probes.append(zone.probe(q))
    energies = [sqrt(p["pole_E2"]) for p in probes]
    gap = energies[1]-energies[0]
    if gap <= 0:
        raise ArithmeticError("lost interval")
    def difference(k):
        a, b = (e*p[k] for e, p in zip(energies, probes))
        return (b-a)/gap
    return dict(q=q, n=n, periods=r, pitch=zone.h, probes=probes, gap=gap,
                bare=difference("bare"), half=difference("half"))


def smaller(q, n, channel):
    ring = Ring(q, n, 4)
    ring.lam *= channel/100
    flat = ring.solve(0., "half")
    drift = abs(flat["even"]-flat["odd"])
    samples, slopes = [], []
    for eps in (.00025, .000125, .0000625):
        a, b = (ring.solve(sign*eps, "half") for sign in (1, -1))
        samples.extend((a, b))
        drift = max(drift, abs(a["even"]-b["odd"]), abs(a["odd"]-b["even"]))
        slopes.append(((a["even"]-a["odd"])-(b["even"]-b["odd"]))/(2*eps))
    coarse, fine = [(4*b-a)/3 for a, b in zip(slopes, slopes[1:])]
    spectra = [flat, *samples]
    margin = min(row["margin"] for row in spectra)
    isolation = min(row["threshold"]-max(row["even"], row["odd"]) for row in spectra)
    flags = [label for label, good in (("parity", drift < 1e-9), ("level", fine > 0),
             ("stability", margin > 0), ("bound", isolation > 0)) if not good]
    return dict(q=q, n=n, periods=4, pitch=ring.h, strength=ring.lam, channel=channel,
                flat=flat, samples=samples, slopes=slopes, coarse=coarse, fine=fine,
                margin=margin, isolation=isolation, exchange=drift, flags=flags)


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_refine")
    if part in RATIOS:
        q = transfer(part)
        return dict(grids={f"{n}-{r}": derivative(q, n, r) for n, r in PITCHES}, flags=[])
    tag, n, j = part.split("-")
    return smaller(transfer(tag), int(n), int(j))


def review(rows):
    first = json.loads(FIRST.read_bytes())
    if first["flags"] != {"review": ["pitch-left"]}:
        raise ValueError("lost initial miss")
    flags, comparison = [], {}
    for tag in RATIOS:
        old = first["audit"]["ring"][tag]
        target = old["target"]
        grids = rows[tag]["grids"]
        def split(key, sample):
            d = grids[key]
            if abs(sample["gap"]-d["gap"]) >= 1e-10:
                raise ValueError("different flat preparations")
            return dict(**sample, remainder=sample["slope"]-d["half"],
                        regulator=d["half"]-target, error=sample["slope"]-target)
        previous = {k: split(k, sample) for k, sample in old["values"].items()}
        updated = {}
        for n in (96, 144):
            pair = [rows[f"{tag}-{n}-{j}"] for j in (99, 101)]
            sample = split(f"{n}-4", combine(*pair))
            updated[str(n)] = sample
            if abs(sample["remainder"]) >= 1e-5:
                flags.append(f"field-{tag}-{n}")
            if n == 144 and abs(sample["error"]) >= .01:
                flags.append("pitch-"+tag)
        residuals = {k: g["half"]-target for k, g in grids.items()}
        if abs(residuals["1536-4"]) >= .0001:
            flags.append("derivative-"+tag)
        comparison[tag] = dict(target=target, previous=previous, updated=updated,
                               residuals=residuals)
    for n in ("96", "144"):
        if not comparison["left"]["updated"][n]["slope"] > 0 > comparison["right"]["updated"][n]["slope"]:
            flags.append("flanks-"+n)
    return dict(comparison=comparison, flags=flags)


if __name__ == "__main__":
    run("maxwell-pitch", PARTS, SOURCES, evaluate, review)
