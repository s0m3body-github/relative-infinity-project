"""Recombine existing beams and replay the original 100 eV training protocol."""

import json
from pathlib import Path
import tempfile
import numpy as np
from quantum.electron_current.collision_light.response.distorted_return import model
from quantum.electron_current.collision_light.response.separated_pair import material
from quantum.electron_current.collision_light.response.spectral_target import reduce
from .encounter_eighth import CALIBRATION, GATE, ORIGIN
from .extended_beam_audit import REGISTER, bundle, frozen_counts, native_packet
from .field_activation import POWERS, activation, compare, training, selective_counts


def native(n, energy, work, groups, forecasts, selective):
    i = groups["surfaces"]["jobs"][f"surface-phase-{n}-{energy:g}"]
    score = bundle(i)[1]["surface-counts.json"]
    field = model.FIELDS["channel"]
    source = field.source(n, energy)
    if energy == 30:
        native_packet(n, energy, forecasts, score["inputs"], work)
        source = work
    cfg, direct, data = reduce.load(n, 40, energy, source)
    modes = field.sectors(n, direct, data)
    fit = model.load_fit(field)["primary"]["strength"]
    fractions = bundle(CALIBRATION, score["inputs"][CALIBRATION])[1][
        "encounter-fractions.json"
    ]["panels"]
    coords = bundle(ORIGIN, score["inputs"][ORIGIN])[1]["joint-orbital-phases.json"][
        "results"
    ]["with_protected"]["separate"]["point"]
    gates = bundle(GATE, score["inputs"][GATE])[1]["encounter-threshold.json"]["trials"]
    (gate,) = [
        t
        for t in gates
        if t["protected"] == [246, 246]
        and t["radius"] == 1.5
        and t["sign"] == -1
        and t["donor"] == "singlet-ground"
    ]
    output = {}
    endpoints = {}
    strengths = dict(zero=0.0, trained=fit)
    if energy != 100:
        strengths.update(
            {f"coherent-{power}": fit * activation(energy, power) for power in POWERS}
        )
    for key, g in strengths.items():
        blocks, defect = material.outgoing(modes, direct, g, model.SCALE)
        if defect > 2e-6:
            raise ArithmeticError("Open-channel flux imbalance")
        packet = reduce.low_columns(data, direct, cfg, blocks)
        anchor = fractions.get(f"{n}@{energy:g}", fractions[f"{n}@54.4"])
        if selective and key in ("zero", "trained"):
            endpoints[key] = packet
        output[key] = frozen_counts(
            packet,
            energy,
            score["rows"],
            anchor,
            coords,
            gate["fractions"][f"{energy:g}"],
        )
    if not np.allclose(
        np.array(output["trained"]["frozen"]["orbitals"])[:, 2],
        score["zero_values"],
        rtol=0,
        atol=1e-8,
    ):
        raise ArithmeticError("Trained field changed the archived detector reading")
    if selective:
        output.update(
            selective_counts(
                endpoints["zero"],
                endpoints["trained"],
                energy,
                score["rows"],
                anchor,
                coords,
                gate["fractions"][f"{energy:g}"],
            )
        )
    return compare(output, score["rows"], energy)


def replay(selective=False):
    groups = json.loads((REGISTER / "suspension-experiments.json").read_bytes())[
        "groups"
    ]
    forecasts = json.loads((REGISTER / "hydrogen-encounter-runs.json").read_bytes())[
        "groups"
    ]["forecast"]
    out = dict(training=training(), panels={})
    with tempfile.TemporaryDirectory(dir="build") as temp:
        for e in (54.0, 30.0, 50.0, 100.0):
            for n in (34, 36):
                out["panels"][f"{n}@{e:g}"] = native(
                    n, e, Path(temp), groups, forecasts, selective
                )
    return out


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selective", action="store_true")
    print(json.dumps(replay(parser.parse_args().selective), allow_nan=False))
