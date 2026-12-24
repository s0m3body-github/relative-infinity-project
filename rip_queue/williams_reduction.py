"""Reconstruct the Williams detector with the two audited sets of incident waves."""

import json
import sys
from itertools import product
from math import fsum, isfinite
from pathlib import Path

from .campaign import BASES
from .data import members, sha
from .science import dataset, evidence, verdict, williams_detector, williams_inputs

ENERGY = 54.4
ANGLE = 100
SECTORS = range(5, 17)
MANIFESTS = Path(__file__).parent / "datasets"
SOLVER_REVISION = "8c580feea16ba4225e85c9a1216f150725002eef"


def solver_packets(n):
    results = dataset("williams-solver-results")
    source_hash = sha(MANIFESTS / "williams-inputs.sha256")
    packets = {}
    for member, digest in members(MANIFESTS / "williams-solver-results.sha256").items():
        path = results / member
        if sha(path) != digest:
            raise ValueError(f"Evidence checksum changed for {member}")
        package = json.loads(path.read_bytes())
        run = package["run"]
        if BASES[run["parameters"]["basis"]] != n:
            continue
        j = run["parameters"]["j"]
        record = package["files"][f"exchange-{n}-{j}.json"]["data"]
        if not (
            j in SECTORS and j not in packets and path.stem == run["id"]
            and run["recipe"] == "williams-solver-audit"
            and run["revision"] == SOLVER_REVISION and run["status"] == "completed"
            and run["verdict"] == "diagnostic" and [r["ok"] for r in package["receipts"]] == [True]
            and package["inputs"]["williams-inputs"] == source_hash
            and (record["orbitals"], record["energy_eV"], record["J"]) == (n, ENERGY, j)
            and record["archive_member"] == f"build/hydrogen-spectral-target/n{n}-r40/{ENERGY}-{j}.json"
            and record["methods"] == [["direct", "direct"], ["gmres", "gmres"]]
            and record["outcome"] == "independent columns agree"
        ):
            raise ValueError(f"Mismatched solver evidence for {n} orbitals at J={j}")
        packets[j] = (record, dict(J=j, run=run["id"], sha256=digest))
    if set(packets) != set(SECTORS):
        raise ValueError(f"Incomplete solver coverage for {n} orbitals")
    return packets


def corrected_columns(columns, corrections):
    """Keep the original channel order and radial phase for each pair of spin amplitudes."""
    updated = []
    for c, delta in zip(columns, corrections, strict=True):
        if len(c) != 5 or len(delta) != 4 or c[:2] != delta[:2]:
            raise ValueError("Mismatched outgoing channel labels")
        amplitudes = []
        for z, dz in zip(c[2:4], delta[2:], strict=True):
            if len(z) != 2 or len(dz) != 2:
                raise ValueError("A complex amplitude needs two components")
            value = complex(*z) + complex(*dz)
            if not (isfinite(value.real) and isfinite(value.imag)):
                raise ValueError("Nonfinite outgoing amplitude")
            amplitudes.append([value.real, value.imag])
        updated.append([*c[:2], *amplitudes, c[4]])
    return updated


def reading(run):
    from quantum.electron_current.collision_light import readout

    r = readout.intensities(run, ENERGY, ANGLE)
    return dict(summed=r["excitation"], s_over_p=r["two_s"] / r["two_p"])


def mixed_solver_ranges(before, after, *, detector=None):
    """Evaluate every sectorwise choice with the ordinary coherent detector."""
    energy = str(ENERGY)
    old, new = (run["partials"][energy] for run in (before, after))
    if set(old) != {str(j) for j in range(113)} or set(new) != set(old):
        raise ValueError("Missing sector in outgoing waves")
    if any(old[j] != new[j] for j in old if int(j) not in SECTORS):
        raise ValueError("An unaudited sector changed")
    rows = dict(old)
    hybrid = dict(before, partials={energy: rows})
    detector = reading if detector is None else detector
    ranges = {key: [v, v] for key, v in detector(before).items()}
    for choices in product((old, new), repeat=len(SECTORS)):
        for j, choice in zip(SECTORS, choices, strict=True):
            rows[str(j)] = choice[str(j)]
        for key, v in detector(hybrid).items():
            if not isfinite(v):
                raise ArithmeticError("Nonfinite detector reading")
            bounds = ranges[key]
            bounds[0] = min(bounds[0], v)
            bounds[1] = max(bounds[1], v)
    return ranges


def reduce_detector(n):
    from quantum.electron_current.collision_light.response.angular_exchange import primary
    from quantum.electron_current.collision_light.response.distorted_return import band_phase, model

    packets = solver_packets(n)
    inputs = williams_inputs(n)
    before, strength = williams_detector(n, inputs)
    baseline = reading(before)
    frozen = json.loads((model.DATA / "matrix-diagnostic.json").read_bytes())[str(n)]["original"]["100"]
    if abs(baseline["summed"] - frozen["excitation"]) > 1e-12 or abs(
        baseline["s_over_p"] - frozen["two_s"] / frozen["two_p"]
    ) > 1e-10:
        raise ArithmeticError("The archived detector failed to reproduce")
    partials = inputs[2]["partials"][str(ENERGY)]
    for j, (record, _) in packets.items():
        row = partials[str(j)]
        row["open"] = corrected_columns(row["open"], record["direct_minus_archive"])
        row["defect"] = max(
            abs(fsum(abs(complex(*c[s])) ** 2 for c in row["open"]) - 1) for s in (2, 3)
        )
        if abs(row["defect"] - record["maximum_flux_defects"][0]) > 1e-14:
            raise ArithmeticError(f"The reconstructed direct flux changed at J={j}")
    after, second_strength = williams_detector(n, inputs)
    if second_strength != strength:
        raise ValueError("The 100 eV calibration changed")
    direct = reading(after)
    ranges = mixed_solver_ranges(before, after)
    summed = next(r for r in primary.points("summed") if r.angle == ANGLE)
    measured = dict(summed=(summed.observed, summed.two_sd, summed.reference),
                    s_over_p=band_phase.ratio_rows()[ANGLE])
    scores = {}
    for key, (obs, width, ref) in measured.items():
        scores[key] = dict(
            observed=obs, printed_two_sd=width, reference=ref, archived=baseline[key],
            direct=direct[key], shift=direct[key] - baseline[key], mixed_range=ranges[key],
            signed_residual=direct[key] - obs, reference_residual=ref - obs,
            pass_direct=abs(direct[key] - obs) <= width,
        )
    evidence(f"detector-{n}", dict(
        orbitals=n, energy_eV=ENERGY, angle_deg=ANGLE, strength=strength,
        summed_units="Bohr^2/sr", sector_choices=2 ** len(SECTORS),
        solver_inputs=[packets[j][1] for j in SECTORS], scores=scores,
    ))
    verdict("pass" if all(r["pass_direct"] for r in scores.values()) else "gap")
    print(json.dumps(scores), flush=True)


if __name__ == "__main__":
    reduce_detector(BASES[sys.argv[1]])
