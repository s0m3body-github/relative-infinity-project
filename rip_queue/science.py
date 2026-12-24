"""Numerical adapters for the built-in recipes. New RIP recipes can use any versioned module."""

from collections import Counter
import hashlib
from itertools import combinations
import json
from pathlib import Path
import os
import shutil
import sys
from .data import save


def work():
    return Path(os.environ["RIP_WORK"])


def verdict(value):
    (work() / "receipts" / (os.environ["RIP_STEP_TOKEN"] + ".verdict")).write_text(
        value + "\n"
    )


def evidence(name, result):
    path = work() / "evidence" / (name + ".json")
    save(path, result)
    path.chmod(0o640)


def dataset(name):
    return Path(json.loads(os.environ["RIP_DATASETS"])[name])


def measure(preparation, case):
    from simulator.evidence import evaluate

    reports = evaluate(preparation, None if case == "all" else case)
    if not reports or (case != "all" and [r["case"] for r in reports] != [case]):
        raise ValueError("Unregistered case")
    raw = work() / "raw" / "measurement-reports.json"
    save(raw, reports)
    # JSON-normalize integer dictionary keys once before computing stable digests.
    normalized = json.loads(raw.read_bytes())

    def checksum(report):
        return hashlib.sha256(
            json.dumps(
                report, sort_keys=True, allow_nan=False, separators=(",", ":")
            ).encode()
        ).hexdigest()

    results = [
        dict(
            case=r["case"],
            criterion=r["criterion"],
            candidate=r["status"],
            reference=r["standard"]["status"],
            source=r["source"],
            counts=len(r["comparison"]["points"]),
            report_sha256=checksum(r),
            **({"points": r["comparison"]["points"]} if len(reports) == 1 else {}),
        )
        for r in normalized
    ]
    evidence(
        "measurements",
        dict(
            preparation=preparation,
            cases=len(results),
            observations=sum(r["counts"] for r in results),
            report_sha256=checksum(normalized),
            scores=dict(
                Counter(r["candidate"] + "/" + r["reference"] for r in results)
            ),
            readings=results,
        ),
    )
    verdict("pass" if all(r["status"] == "PASS" for r in reports) else "gap")
    print(
        f"{len(results)} registered comparisons completed for {preparation}", flush=True
    )


COLLISION = Path("build/hydrogen-distorted-return/collision")


def sector(j):
    from quantum.electron_current.collision_light.response.spectral_target import solve

    if j not in (3, 4):
        raise ValueError("Pilot sectors are 3 and 4")
    from quantum.electron_current.collision_light.response.distorted_return import (
        recovery,
    )
    from quantum.electron_current.collision_light import generate

    folder = COLLISION / "n34-r40"
    solve.run(34, 40, [77.0], COLLISION, 1, j, j)
    path = folder / f"77.0-{j}.json"
    generate.initialize(solve.configuration(34, 40, folder))
    defect, _ = recovery.read_sector(path, 77.0, j)
    new = json.loads(path.read_bytes())
    old = json.loads((dataset("pilot-reference") / path).read_bytes())
    if [v[:2] for v in new["open"]] != [v[:2] for v in old["open"]]:
        raise ValueError("Open channels differ")
    err = max(
        abs(complex(*v[i]) - complex(*w[i]))
        for v, w in zip(new["open"], old["open"], strict=True)
        for i in (2, 3)
    )
    if err > 1e-8:
        raise ValueError(f"Unmatched spin amplitude at J={j}, error {err}")
    evidence(
        f"sector-{j}",
        dict(energy_eV=77, J=j, max_spin_amplitude_error=err, flux_defect=defect),
    )
    print(
        f"J={j}: verified {len(new['open'])} open channels, maximum error {err:.3g}",
        flush=True,
    )


def pilot_reading():
    from quantum.electron_current.collision_light.response.distorted_return import (
        ionization,
        model,
        measurements,
    )

    folder = COLLISION / "n34-r40"
    support = dataset("pilot-support") / folder
    for j in range(113):
        p = folder / f"77.0-{j}.json"
        if j not in (3, 4):
            shutil.copyfile(support / p.name, p)
    record = ionization.calculate(34, 77.0)
    got = record["laws"]["distorted"]["finite"]["asymmetry"]
    expected = json.loads((model.DATA / "ion-34-77.json").read_bytes())["laws"][
        "distorted"
    ]["finite"]["asymmetry"]
    if round(expected, 8) != round(got, 8):
        raise ArithmeticError(f"77 eV contrast differs: {got}")
    obs = next(r for r in measurements.ion_rows() if r["energy_eV"] == 77)
    save(work() / "raw" / "spin-flux.json", record)
    evidence(
        "spin-reading",
        dict(
            energy_eV=77,
            asymmetry=got,
            archived=expected,
            observed=obs["rev"],
            uncertainty=obs["rev_error"],
            reference=obs["cco"],
            signed_residual=got - obs["rev"],
            reference_residual=obs["cco"] - obs["rev"],
        ),
    )
    verdict("pass")
    print(f"77 eV spin asymmetry {got:.10f}", flush=True)


def interference(parts, weight):
    direct = {n: weight * abs(z) ** 2 for n, z in parts.items()}
    cross = {
        f"{a} / {b}": 2 * weight * (parts[a] * parts[b].conjugate()).real
        for a, b in combinations(parts, 2)
    }
    total = weight * abs(sum(parts.values())) ** 2
    if abs(sum(direct.values()) + sum(cross.values()) - total) > 1e-12:
        raise ArithmeticError("Coherent sum did not close")
    return dict(
        amplitudes={n: [z.real, z.imag] for n, z in parts.items()},
        diagonal=direct,
        cross=cross,
        total=total,
    )


def williams_inputs(n):
    from quantum.electron_current.collision_light.response.spectral_target import reduce
    from quantum.electron_current.collision_light.response.distorted_return import model

    if n not in (34, 36):
        raise ValueError("Undeclared hydrogen target")
    energy = 54.4
    source = model.FIELDS["channel"].source(n, energy)
    folder = source / f"n{n}-r40"
    shutil.copytree(dataset("williams-inputs") / folder, folder, dirs_exist_ok=True)
    return reduce.load(n, 40, energy, source)


def williams_detector(n, inputs=None):
    from quantum.electron_current.collision_light.response.separated_pair import material
    from quantum.electron_current.collision_light.response.spectral_target import reduce
    from quantum.electron_current.collision_light.response.distorted_return import model

    cfg, direct, data = williams_inputs(n) if inputs is None else inputs
    field = model.FIELDS["channel"]
    sectors = field.sectors(n, direct, data)
    strength = model.load_fit(field)["primary"]["strength"]
    blocks, _ = material.outgoing(sectors, direct, strength, model.SCALE)
    low = reduce.low_columns(data, direct, cfg, blocks)
    return low, strength


def direction(n):
    from quantum.electron_current.collision_light import readout
    from quantum.electron_current.collision_light.response.angular_exchange import primary
    from quantum.electron_current.collision_light.response.distorted_return import model
    energy, theta = 54.4, 100
    low, strength = williams_detector(n)
    ends = (-1, 4, 16, 32, 112)
    names = ("Born", "J 0–4", "J 5–16", "J 17–32", "J 33–112")
    cumulative = [readout.amplitudes(low, energy, theta, lmax=j) for j in ends]
    details = {}
    total = 0
    for i, channel in ((1, "2s m=0"), (2, "2p m=0"), (3, "2p |m|=1")):
        for spin, tag in enumerate(("singlet", "triplet")):
            zs = [row[i][1][spin] for row in cumulative]
            parts = dict(
                zip(names, [zs[0], *(b - a for a, b in zip(zs, zs[1:]))], strict=True)
            )
            values = interference(
                parts,
                cumulative[-1][i][0]
                * readout.SPIN_WEIGHTS[spin]
                * (2 if i == 3 else 1),
            )
            details[f"{channel}, {tag}"] = values
            total += values["total"]
    direct_total = readout.intensities(low, energy, theta)["excitation"]
    if abs(total - direct_total) > 1e-12:
        raise ArithmeticError("Bands disagree with full detector")
    frozen = json.loads((model.DATA / "matrix-diagnostic.json").read_bytes())[str(n)][
        "original"
    ]["100"]["excitation"]
    if abs(total - frozen) > 1e-10:
        raise ArithmeticError("The archived detector baseline changed")
    obs = next(p for p in primary.points("summed") if p.angle == theta)
    evidence(
        f"williams-{n}",
        dict(
            orbitals=n,
            energy_eV=energy,
            angle_deg=theta,
            units="Bohr^2/sr",
            strength=strength,
            predicted=total,
            observed=obs.observed,
            printed_two_sd=obs.two_sd,
            reference=obs.reference,
            signed_residual=total - obs.observed,
            reference_residual=obs.reference - obs.observed,
            contributions=details,
        ),
    )
    verdict("pass" if abs(total - obs.observed) <= obs.two_sd else "gap")
    print(
        f"{n} orbitals at {theta} degrees: {total:.10f}; measured {obs.observed}",
        flush=True,
    )


if __name__ == "__main__":
    cmd, *args = sys.argv[1:]
    if cmd == "measure":
        measure(*args)
    elif cmd == "sector":
        sector(int(args[0]))
    elif cmd == "pilot-reading":
        pilot_reading()
    elif cmd == "direction":
        direction(int(args[0]))
    else:
        raise SystemExit("Unknown scientific task")
