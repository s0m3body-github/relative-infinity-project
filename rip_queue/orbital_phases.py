"""Feasibility of one spin- and orbital-dependent phase law on the Williams panel."""

from fractions import Fraction as F
from math import cos, sin, pi
import sys
from scipy.optimize import linprog
from quantum.electron_current.collision_light import readout
from quantum.electron_current.collision_light.response.angular_exchange import primary
from quantum.electron_current.collision_light.response.distorted_return import (
    band_phase,
)
from .science import evidence, verdict, williams_detector
from .spin_phase import inside, upper_bound


def share_orbitals(row):
    return [row[0], *(s + p for s, p in zip(row[1:5], row[5:], strict=True))]


def certificate(cuts):
    n = len(cuts[0]) - 1
    dirs = []
    for k in range(0, n, 2):
        for i in range(96):
            v = [0.0] * n
            v[k : k + 2] = cos(2 * pi * i / 96), sin(2 * pi * i / 96)
            dirs.append([*v, 0])
    # Normalize each margin to keep the numerical witness away from every edge.
    scale = [max(abs(q) for q in r) or F(1) for r in cuts]
    normalized = [[float(v / s) for v in r] for r, s in zip(cuts, scale, strict=True)]
    A = [[*[-v for v in r[1:]], 1] for r in normalized] + dirs

    def search(radius):
        return linprog(
            [0] * n + [-1],
            A_ub=A,
            b_ub=[r[0] for r in normalized] + [radius] * len(dirs),
            bounds=[(None, None)] * (n + 1),
        )

    inner = search(cos(pi / 96) * (1 - 1e-8))
    if inner.success:
        witness = list(map(float, inner.x[:n]))
        if inside(witness, cuts):
            return dict(decision="witness", point=witness)
    outer = search(1.0)
    if outer.success:
        weights = [
            F(max(0.0, -float(w))) / s
            for w, s in zip(outer.ineqlin.marginals[: len(cuts)], scale, strict=True)
        ]
        bound = upper_bound([0] * (n + 1), cuts, weights)
        if bound < 0:
            return dict(
                decision="excluded",
                upper_weighted_margin=str(bound),
                weights={i: str(w) for i, w in enumerate(weights) if w},
            )
    return dict(decision="unresolved")


def measured_panel(packet):
    rows = [
        (r.angle, r.label, r.channel, r.observed, r.two_sd, r.reference)
        for group in ("summed", "orbitals", "photon")
        for r in primary.points(group)
    ]
    rows.extend(
        (a, "2s/2p", "s_over_p", *values)
        for a, values in band_phase.ratio_rows().items()
    )
    angles = {}
    one = [F(1)] + [F(0)] * 8
    for angle in sorted({r[0] for r in rows}):
        early, through, full = [
            readout.amplitudes(packet, 54.4, angle, lmax=j) for j in (4, 16, 112)
        ]

        def product(i, j):
            v = [0j] * 9
            offset = 1 if i == 1 else 5
            for s, weight in enumerate(readout.SPIN_WEIGHTS):
                b = through[i][1][s] - early[i][1][s]
                d = through[j][1][s] - early[j][1][s]
                a, c = full[i][1][s] - b, full[j][1][s] - d
                scale = weight * full[i][0]
                u, w = b * c.conjugate(), a * d.conjugate()
                v[0] += scale * (a * c.conjugate() + b * d.conjugate())
                v[offset + 2 * s] = scale * (u + w)
                v[offset + 2 * s + 1] = scale * 1j * (u - w)
            return [F(z.real) for z in v]

        s, p0, p1 = product(1, 1), product(2, 2), product(3, 3)
        p = [a + 2 * b for a, b in zip(p0, p1, strict=True)]
        total = [a + b for a, b in zip(s, p, strict=True)]
        # A strictly positive denominator permits clearing every ratio inequality.
        if upper_bound([-q for q in p], [], []) >= 0:
            raise ArithmeticError(
                "Positive 2p yield not certified across the phase family"
            )
        angles[angle] = dict(
            two_s=(s, one),
            two_p=(p, one),
            excitation=(total, one),
            s_over_p=(s, p),
            lam=(p0, p),
            real=(product(3, 2), p),
        )
    panel = []
    originals = {angle: readout.intensities(packet, 54.4, angle) for angle in angles}
    for a, label, channel, obs, width, ref in rows:
        num, den = angles[a][channel]
        low, high = [F(str(obs)) + sgn * F(str(width)) for sgn in (-1, 1)]
        identity = lambda v: v[0] + sum(v[1::2])
        forecast = float(identity(num) / identity(den))
        original = originals[a]
        value = (
            original["two_s"] / original["two_p"]
            if channel == "s_over_p"
            else original[channel]
        )
        if abs(forecast - value) > 1e-12:
            raise ArithmeticError("Zero extra phase changed a measured detector")
        cuts = [
            [x - low * y for x, y in zip(num, den, strict=True)],
            [high * y - x for x, y in zip(num, den, strict=True)],
        ]
        panel.append(
            dict(
                angle=a,
                label=label,
                cuts=cuts,
                original=value,
                observed=obs,
                width=width,
                reference=ref,
            )
        )
    return panel


def run(model):
    from .target_response import collision_packet

    if model in ("34", "36"):
        packet, strength = williams_detector(int(model))
        hashes = {}
    else:
        packet, _, hashes = collision_packet(model)
        strength = 0.0
    panel = measured_panel(packet)
    key = {(20, "2s method 2"), (70, "2s method 2"), (100, "summed"), (100, "2s/2p")}
    reference = {
        i
        for i, r in enumerate(panel)
        if abs(r["reference"] - r["observed"]) <= r["width"]
    }
    protected = {
        i
        for i in reference
        if abs(panel[i]["original"] - panel[i]["observed"]) <= panel[i]["width"]
    }
    anchors = {i for i, r in enumerate(panel) if (r["angle"], r["label"]) in key}
    if len(anchors) != 4 or len(panel) != 69:
        raise ValueError("Incomplete Williams panel")
    forward = next(
        i for i, r in enumerate(panel) if (r["angle"], r["label"]) == (20, "2s/2p")
    )
    results = {}
    for name, ids in (
        ("four", anchors),
        ("with_forward_ratio", anchors | {forward}),
        ("with_protected", anchors | protected),
        ("all_reference", anchors | reference),
    ):
        cuts = [c for i in sorted(ids) for c in panel[i]["cuts"]]
        results[name] = dict(
            rows=sorted(ids),
            shared=certificate([share_orbitals(c) for c in cuts]),
            separate=certificate(cuts),
        )
    for row in panel:
        row["cuts"] = [list(map(str, c)) for c in row["cuts"]]
    evidence(
        "orbital-phases",
        dict(
            model=model, strength=strength, inputs=hashes, rows=panel, results=results
        ),
    )
    verdict("diagnostic")


def score_point(rows, coordinates):
    point = [F(1), *map(F, coordinates)]
    panel = []
    for row in rows:
        margins = [
            sum(F(q) * x for q, x in zip(cut, point, strict=True))
            for cut in row["cuts"]
        ]
        width, measured = F(str(row["width"])), F(str(row["observed"]))
        denominator = sum(margins) / (2 * width)
        if denominator <= 0:
            raise ArithmeticError("An orbital readout needs a positive denominator")
        residual = margins[0] / denominator - width
        panel.append(dict(angle=row["angle"], label=row["label"],
                          observed=float(measured), prediction=float(measured + residual),
                          signed_residual=float(residual), printed_width=float(width),
                          passes=abs(residual) <= width, standard=row["reference"]))
    return panel


def joint(group):
    from .parallel_reductions import parents

    packets, hashes = parents("hydrogen-orbital-phases")
    models = {"archived": ("34", "36"), "enlarged": ("angular", "radial")}[group]
    data = {}
    for params, files in packets:
        record = files["orbital-phases.json"]
        if record["model"] != params["model"]:
            raise ValueError("Phase panel has the wrong target")
        data[params["model"]] = record
    if set(data) != set(models):
        raise ValueError("Expected the two targets with a common preparation")
    results = {}
    for name in ("four", "with_forward_ratio", "with_protected", "all_reference"):
        cuts = [
            list(map(F, cut))
            for model in models
            for i in data[model]["results"][name]["rows"]
            for cut in data[model]["rows"][i]["cuts"]
        ]
        results[name] = dict(
            shared=certificate([share_orbitals(c) for c in cuts]),
            separate=certificate(cuts),
        )
    result = results["with_protected"]["separate"]
    panels = {}
    if result["decision"] == "witness":
        panels = {model: score_point(data[model]["rows"], result["point"]) for model in models}
    evidence(
        "joint-orbital-phases",
        dict(models=models, results=results, panels=panels, inputs=hashes),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    if sys.argv[1] == "joint":
        joint(sys.argv[2])
    else:
        run(sys.argv[1])
