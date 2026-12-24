"""Carry the frozen Williams spin and orbital means to independently prepared beam energies."""

import cmath
from math import acos, cos, isfinite, sqrt
import sys

from .science import evidence, verdict

ANCHOR = 54.4
ORIGIN = "62b41e28dd5c4decb7f8b33c735577f1"
LAWS = ("constant", "fixed-length")


def transported(mean, energy, law):
    if not isfinite(energy) or energy <= 0 or not abs(mean) <= 1:
        raise ValueError(
            "Require a finite positive beam energy and a physical mean phase."
        )
    if law == "constant":
        return mean
    if law != "fixed-length":
        raise ValueError("Unknown collision phase transfer")
    duration = sqrt(ANCHOR / energy)
    # Two equal probabilities at the principal mean angle plus or minus acos(|z|).
    return cmath.exp(1j * duration * cmath.phase(mean)) * cos(
        duration * acos(abs(mean))
    )


def observations(energy):
    from quantum.electron_current.collision_light import records
    from quantum.electron_current.collision_light.response import mixture
    from quantum.electron_current.collision_light.response.angular_exchange import (
        heldout,
        primary,
    )
    from quantum.electron_current.collision_light.response.distorted_return import (
        band_phase,
    )
    from quantum.electron_current.collision_light.response.pair_contact import figure
    from quantum.electron_current.collision_light.response.separated_pair import phase

    def point(a, c, panel, n, data, ref):
        return dict(angle=a, channel=c, panel=panel, bars=n, data=data, reference=ref)

    def symmetric(y, width):
        return dict(observed=y, lower=y - width, upper=y + width)

    if energy == 16.5:
        for r in phase.observations():
            yield point(r["angle"], r["parameter"], "signed phase", 1, r, r["wang"])
        for r in figure.readings():
            yield point(
                r["angle_deg"],
                {"2s": "two_s", "2p": "two_p"}[r["state"]],
                "resolved orbital",
                1,
                r,
                r["wang"],
            )
    elif energy == 50:
        for r in heldout.observations():
            yield point(
                r["angle_deg"], "excitation", "absolute excitation", 2, r, r["standard"]
            )
    elif energy == 54:
        for r in records.rows(records.impact.HERE / "data/impact_angles.csv"):
            if float(r["energy_eV"]) == energy:
                yield point(
                    int(r["angle_deg"]),
                    "excitation",
                    "absolute excitation",
                    2,
                    symmetric(float(r["observed"]), float(r["quoted"])),
                    float(r["cco"]),
                )
    elif energy == 100:
        for r in mixture.measurements():
            yield point(
                r["angle_deg"],
                "excitation",
                "helium-normalized excitation",
                2,
                r,
                r["cco"],
            )
    elif energy == ANCHOR:
        for name in ("summed", "orbitals", "photon"):
            for r in primary.points(name):
                yield point(
                    r.angle,
                    r.channel,
                    r.label,
                    1,
                    symmetric(r.observed, r.two_sd),
                    r.reference,
                )
        for a, (y, w, ref) in band_phase.ratio_rows().items():
            yield point(a, "s_over_p", "2s/2p", 1, symmetric(y, w), ref)
    else:
        raise ValueError("Unregistered energy")


def prepared_packet(n, energy):
    from . import exit_campaign as camp
    from quantum.electron_current.collision_light.response.distorted_return import model
    from quantum.electron_current.collision_light.response.separated_pair import (
        material,
    )
    from quantum.electron_current.collision_light.response.spectral_target import reduce

    group = camp.groups()[f"n{n}-e{energy:g}"]
    camp.stage(group)
    cfg, direct, data = reduce.load(n, 40, energy, camp.ROOT / "incident")
    field = model.FIELDS["channel"]
    strength = model.load_fit(field)["primary"]["strength"]
    sectors = field.sectors(n, direct, data)
    if any(set(s) != set(range(113)) for s in sectors):
        raise ValueError("Incomplete hydrogen sectors")
    blocks, flux = material.outgoing(sectors, direct, strength, model.SCALE)
    if flux > 2e-6:
        raise ArithmeticError("The original scattering preparation loses flux")
    packet = reduce.low_columns(data, direct, cfg, blocks)
    return packet, strength, flux


def run(n, energy):
    from .parallel_reductions import parents
    from .spin_transfer import detector
    from quantum.electron_current.collision_light import readout
    from quantum.electron_current.collision_light.response import mixture
    from quantum.electron_current.collision_light.response.distorted_return import (
        measurements,
    )

    packets, hashes = parents("hydrogen-paired-phases")
    if set(hashes) != {ORIGIN} or packets[0][0] != {"group": "archived"}:
        raise ValueError(
            "The four means must come from the frozen two-target comparison"
        )
    fit = packets[0][1]["joint-orbital-phases.json"]
    witness = fit["results"]["with_protected"]["separate"]
    if witness["decision"] != "witness" or len(witness["point"]) != 8:
        raise ValueError("Missing physical phase means")
    coords = witness["point"]
    means = [complex(x, y) for x, y in zip(coords[::2], coords[1::2], strict=True)]
    params = {law: [transported(z, energy, law) for z in means] for law in LAWS}
    packet, strength, flux = prepared_packet(n, energy)
    archive = measurements.result(n, 40, energy)["laws"]["distorted"]["low"]
    obs = list(observations(energy))
    angles = {}
    maximum = 0.0
    for angle in sorted({p["angle"] for p in obs}):
        waves = [
            readout.amplitudes(packet, energy, angle, lmax=j) for j in (4, 16, 112)
        ]
        identity = detector(waves, (1.0, 1.0), True)
        saved = archive[str(angle)]
        maximum = max(
            maximum, *(abs(identity[k] - saved[k]) for k in identity if k != "s_over_p")
        )
        angles[angle] = {
            "original": identity,
            **{
                law: detector(waves, p[:2], True, p_phases=p[2:])
                for law, p in params.items()
            },
        }
    if maximum > 1e-9:
        raise ArithmeticError(
            "The coherent detector differs from the frozen channel calculation"
        )
    anchor = {(r["angle"], r["label"]): r["prediction"] for r in fit["panels"][str(n)]}
    rows = []
    for p in obs:
        a, c = p["angle"], p["channel"]
        y = {name: v[c] for name, v in angles[a].items()}
        if energy == ANCHOR and any(
            abs(y[law] - anchor[a, p["panel"]]) > 1e-9 for law in LAWS
        ):
            raise ArithmeticError(
                "The transferred law fails to recover the frozen 54.4 eV prediction"
            )
        y["standard"] = p["reference"]
        z = {
            name: mixture.signed_error(v, p["data"])
            for name, v in y.items()
            if v is not None
        }
        rows.append(
            dict(
                **p,
                predictions=y,
                signed_bars=z,
                passed={k: abs(x) <= p["bars"] for k, x in z.items()},
            )
        )
    summary = {}
    for panel in sorted({p["panel"] for p in rows}):
        subset = [r for r in rows if r["panel"] == panel]
        protected = [
            r for r in subset if r["passed"]["original"] and r["passed"].get("standard")
        ]
        summary[panel] = dict(
            count=len(subset),
            with_reference=sum(r["reference"] is not None for r in subset),
            passes={
                k: sum(r["passed"].get(k, False) for r in subset)
                for k in ("original", *LAWS, "standard")
            },
            lost_original_and_standard={
                k: [[r["angle"], r["channel"]] for r in protected if not r["passed"][k]]
                for k in LAWS
            },
        )
    evidence(
        "spin-energy",
        dict(
            target=n,
            energy_eV=energy,
            inputs=hashes,
            origin=ORIGIN,
            parameters=coords,
            effective_means={
                law: [[z.real, z.imag] for z in v] for law, v in params.items()
            },
            original_100eV_strength=strength,
            max_original_flux_defect=flux,
            max_identity_difference=maximum,
            summary=summary,
            rows=rows,
        ),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    run(int(sys.argv[1]), float(sys.argv[2]))
