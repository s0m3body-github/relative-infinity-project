"""Transfer the 34-orbital 2s spin example to the full Williams detector."""

import sys
from quantum.electron_current.collision_light import readout
from quantum.electron_current.collision_light.response.angular_exchange import primary
from quantum.electron_current.collision_light.response.distorted_return import (
    band_phase,
)
from .science import evidence, verdict, williams_detector

ORIGIN = "4108a42619b945b28cff5ce5604fa2f1"
ORIGIN_SHA256 = "148fff3a3ffd71121edf0f0595e19723ea2639cb6722e57a220bc7c37920ae16"
PHASES = (
    -0.31365849715490385 - 0.9494578222901313j,
    0.8620359153589128 + 0.5061865129661538j,
)


def mean_product(a, b, c, d, z):
    """Mean of (a + exp(i phi)b) times the conjugate of (c + exp(i phi)d)."""
    return (
        a * c.conjugate()
        + b * d.conjugate()
        + z * b * c.conjugate()
        + z.conjugate() * a * d.conjugate()
    )


def detector(waves, phases, vary_p, *, p_phases=None):
    early, through, full = waves

    def product(i, j):
        mean = 0j
        means = phases if i == 1 or p_phases is None else p_phases
        for s, (weight, z) in enumerate(zip(readout.SPIN_WEIGHTS, means, strict=True)):
            b = through[i][1][s] - early[i][1][s] if i == 1 or vary_p else 0j
            d = through[j][1][s] - early[j][1][s] if j == 1 or vary_p else 0j
            a, c = full[i][1][s] - b, full[j][1][s] - d
            mean += weight * mean_product(a, b, c, d, z)
        return full[i][0] * mean

    s = product(1, 1).real
    zero, one = product(2, 2).real, product(3, 3).real
    p = zero + 2 * one
    coherence = product(3, 2) / p
    return dict(
        two_s=s,
        two_p=p,
        excitation=s + p,
        s_over_p=s / p,
        lam=zero / p,
        real=coherence.real,
        imag=coherence.imag,
    )


def run(model):
    from .target_response import collision_packet

    if model in ("34", "36"):
        packet, strength = williams_detector(int(model))
        hashes = {}
    else:
        packet, _, hashes = collision_packet(model)
        strength = 0.0
    inputs = [
        (r.angle, r.label, r.channel, r.observed, r.two_sd, r.reference)
        for group in ("summed", "orbitals", "photon")
        for r in primary.points(group)
    ]
    inputs.extend(
        (a, "2s/2p", "s_over_p", *values)
        for a, values in band_phase.ratio_rows().items()
    )
    angles = {}
    for angle in sorted({r[0] for r in inputs}):
        waves = [readout.amplitudes(packet, 54.4, angle, lmax=j) for j in (4, 16, 112)]
        original = readout.intensities(packet, 54.4, angle)
        original["s_over_p"] = original["two_s"] / original["two_p"]
        replay = detector(waves, (1, 1), True)
        if any(abs(value - original[k]) > 1e-12 for k, value in replay.items()):
            raise ArithmeticError("Coherent spin detector differs from the original")
        angles[angle] = dict(
            original=replay,
            two_s_only=detector(waves, PHASES, False),
            common_to_orbitals=detector(waves, PHASES, True),
        )
    panel = []
    for angle, label, channel, observed, width, reference in inputs:
        values = {k: v[channel] for k, v in angles[angle].items()}
        values["reference"] = reference
        residuals = {k: v - observed for k, v in values.items()}
        panel.append(
            dict(
                angle=angle,
                label=label,
                observed=observed,
                printed_width=width,
                predictions=values,
                residuals=residuals,
                passes={k: abs(v) <= width for k, v in residuals.items()},
            )
        )
    protected = [
        r for r in panel if r["passes"]["original"] and r["passes"]["reference"]
    ]
    lost = {
        k: [[r["angle"], r["label"]] for r in protected if not r["passes"][k]]
        for k in ("two_s_only", "common_to_orbitals")
    }
    evidence(
        "spin-transfer",
        dict(
            model=model,
            strength=strength,
            origin=ORIGIN,
            origin_sha256=ORIGIN_SHA256,
            mean_phases=[[p.real, p.imag] for p in PHASES],
            inputs=hashes,
            rows=panel,
            protected=len(protected),
            lost=lost,
        ),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    run(sys.argv[1])
