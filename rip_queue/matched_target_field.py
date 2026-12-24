"""Apply the archived 100 eV channel field to complete enlarged-atom scattering columns."""

import sys
import numpy as np
from quantum.electron_current.collision_light import generate
from quantum.electron_current.collision_light.response.distorted_return import (
    model as optical,
)
from quantum.electron_current.collision_light.response.separated_pair import material
from .encounter_eighth import CALIBRATION, GATE, ORIGIN
from .extended_beam_audit import frozen_counts
from .field_activation import POWERS, activation, compare, selective_counts
from .parallel_reductions import parents
from .science import evidence, verdict
from .surface_exchange import EXTENDED
from .target_response import COUNTS, collision_packet, sectors, settings


def paired(model, energy, packets, hashes, *, transfer=False, selective=False):
    wave_inputs = [(p, f) for p, f in packets if "block" in p]
    files = {k: v for p, f in packets if "block" not in p for k, v in f.items()}
    packet, flux, _ = collision_packet(model, (wave_inputs, {}), energy)
    previous = files["surface-counts.json"]
    if (previous["model"], previous["energy"], previous["kind"]) != (
        model,
        energy,
        "phase",
    ):
        raise ValueError("Wrong detector control")
    if (
        any(hashes.get(i) != h for i, h in previous["inputs"].items())
        or not {GATE, CALIBRATION, ORIGIN} <= previous["inputs"].keys()
    ):
        raise ValueError("Changed inputs or archived detector calibration")
    generate.initialize(settings(COUNTS[model]))
    atom = generate.low_target(40)
    if not np.allclose(
        atom["energies"], packet["target"]["energies"], rtol=0, atol=1e-10
    ):
        raise ValueError("Incorrect atomic basis")
    rows = {
        str(j): f[f"sector-{j}.json"]
        for p, f in wave_inputs
        for j in sectors(p["block"])
    }
    direct = dict(
        energy=energy,
        born={
            j: [(generate.LOW[c[0]], c[1], c[4]) for c in r["columns"] if c[0] != 0]
            for j, r in rows.items()
        },
    )
    field = optical.FIELDS["channel"]
    eigensystems = field.sectors(
        f"46-{model}", direct, dict(partials={str(energy): rows})
    )
    fitted = optical.load_fit(field)["primary"]["strength"]
    panels = files["encounter-fractions.json"]["panels"]
    anchor = panels[f"{model}@54.4"]
    coords = files["joint-orbital-phases.json"]["results"]["with_protected"][
        "separate"
    ]["point"]
    (gate,) = [
        t
        for t in files["encounter-threshold.json"]["trials"]
        if t["protected"] == [246, 246]
        and t["radius"] == 1.5
        and t["sign"] == -1
        and t["donor"] == "singlet-ground"
    ]
    output = {}
    endpoints = {}
    strengths = {"zero": 0.0, "trained": fitted}
    if transfer:
        strengths.update(
            {
                f"coherent-{power}": fitted * activation(energy, power)
                for power in POWERS
            }
        )
    for name, value in strengths.items():
        blocks, defect = material.outgoing(eigensystems, direct, value, optical.SCALE)
        if max(flux, defect) > 2e-6:
            raise ArithmeticError("Open-channel flux imbalance")
        partials = {}
        for j, r in rows.items():
            cols = [r["columns"][0]]
            for a, l, spins, first in blocks[int(j)]:
                cols.append(
                    [
                        generate.LOW.index(a),
                        l,
                        *[[z.real, z.imag] for z in spins],
                        first,
                    ]
                )
            if name == "zero" and any(
                c[:2] != b[:2]
                or c[4] != b[4]
                or not np.allclose(c[2:4], b[2:4], atol=1e-12, rtol=0)
                for c, b in zip(cols, r["columns"], strict=True)
            ):
                raise ArithmeticError("Zero field changed visible incident columns")
            partials[j] = dict(columns=cols)
        changed = dict(packet, partials={str(energy): partials})
        if selective:
            endpoints[name] = changed
        result = frozen_counts(
            changed,
            energy,
            previous["rows"],
            anchor,
            coords,
            gate["fractions"][f"{energy:g}"],
        )
        if name == "zero" and not np.allclose(
            np.array(result["frozen"]["orbitals"])[:, 2],
            previous["zero_values"],
            rtol=0,
            atol=1e-8,
        ):
            raise ArithmeticError("Zero field fails archived frozen replay")
        output[name] = dict(strength=value, flux_defect=defect, **result)
    if selective:
        output.update(
            selective_counts(
                endpoints["zero"],
                endpoints["trained"],
                energy,
                previous["rows"],
                anchor,
                coords,
                gate["fractions"][f"{energy:g}"],
            )
        )
    if transfer or selective:
        return dict(
            model=model,
            energy=energy,
            field_strength=fitted,
            inputs=hashes,
            fractions={k: activation(energy, k) for k in POWERS},
            scores=compare(output, previous["rows"], energy),
        )
    return dict(model=model, energy=energy, results=output, inputs=hashes)


if __name__ == "__main__":
    packets, hashes = parents(
        (
            *EXTENDED,
            "hydrogen-surface-counts",
            "hydrogen-encounter-threshold",
            "hydrogen-encounter-fractions",
            "hydrogen-paired-phases",
        ),
        revision_group=lambda p: tuple(sorted(p)),
    )
    mode = sys.argv[3] if len(sys.argv) > 3 else "matched"
    key = {
        "matched": "matched-field",
        "transfer": "field-activation",
        "selective": "selective-field",
    }[mode]
    evidence(
        key,
        paired(
            sys.argv[1],
            float(sys.argv[2]),
            packets,
            hashes,
            transfer=mode == "transfer",
            selective=mode == "selective",
        ),
    )
    verdict("diagnostic")
