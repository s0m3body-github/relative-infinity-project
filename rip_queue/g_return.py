"""Eliminate the first two target g orbitals and transfer their low-J outgoing amplitudes."""

import sys

import numpy as np
from scipy import linalg
from quantum.electron_current.collision_light import (
    generate,
    readout,
    records,
    scattering,
)
from . import progress
from .backward_ladder import LEVELS, score, values, witnesses
from .interior_detector import encode
from .interior_intervals import decode
from .matrix_search import couplings
from .pair_matrix import change
from .parallel_reductions import parents
from .satellite_hydrogen import packet
from .science import dataset, evidence, verdict
from .shape_beams import start_point
from .shape_energy_scan import GROUPS
from .target_response import outgoing, settings
from .withheld_wave import INPUTS

ENERGIES = (16.5, 30.0, 50.0, 54.4, 100.0)
LOW = "hydrogen-g-return-low"
TAIL = (
    "hydrogen-g-return-inner",
    "hydrogen-g-return-outer",
    "hydrogen-ladder-inner",
    "hydrogen-ladder-outer",
)


def jsonable(value):
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, np.ndarray):
        return [jsonable(item) for item in value.tolist()]
    if isinstance(value, dict):
        return {key: jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [jsonable(item) for item in value]
    return value


def projected_solve(matrix, rhs, cut):
    """The complex outgoing boundary gives a symmetric matrix, with ordinary transpose."""
    if not 0 < cut < len(matrix):
        raise ValueError("Both retained and eliminated channels must be present")
    source = rhs.reshape(len(matrix), -1)
    coupling = matrix[:cut, cut:]
    eliminated = linalg.solve(
        matrix[cut:, cut:],
        np.column_stack((coupling.T, source[cut:])),
        assume_a="sym",
        check_finite=False,
    )
    response, driven = eliminated[:, :cut], eliminated[:, cut:]
    retained_matrix = linalg.blas.zgemm(
        -1.0,
        coupling,
        response,
        beta=1.0,
        c=matrix[:cut, :cut].copy(order="F"),
        overwrite_c=True,
    )
    retained = linalg.solve(
        retained_matrix,
        source[:cut] - coupling @ driven,
        assume_a="sym",
        overwrite_a=True,
        check_finite=False,
    )
    hidden = driven - response @ retained
    full = np.vstack((retained, hidden)).reshape(rhs.shape)
    direct = linalg.solve(matrix, rhs, assume_a="sym", check_finite=False)
    denom = np.maximum(1.0, np.max(abs(direct.reshape(len(matrix), -1)), axis=0))
    defect = float(
        np.max(np.max(abs(full - direct).reshape(len(matrix), -1), axis=0) / denom)
    )
    if not np.isfinite(defect) or defect > 1e-7:
        raise ArithmeticError(f"Elimination differs from direct solve by {defect}")
    return full, dict(
        relative_defect=defect,
        retained=cut,
        eliminated=len(matrix) - cut,
        feedback_norm=np.linalg.norm(coupling @ hidden, axis=0).tolist(),
    )


def sector(energy, j):
    strengths = {
        "coulomb": np.zeros(11),
        "hundred": start_point("calibration", "constant"),
        "old-constant": np.array(witnesses()["constant"]["strengths"]),
    }
    output = dict(
        energy=energy,
        j=j,
        models={},
        response={},
        checks=[],
        strengths={k: v.tolist() for k, v in strengths.items()},
    )
    for i, model in enumerate(("34", "g2")):
        cfg = settings(LEVELS[model])
        generate.initialize(cfg)
        atom = generate.TARGET
        total = atom[0].energy + energy / readout.HARTREE_EV
        channels = scattering.channel_list(atom, j)
        target_l = [atom[a].l for a, _ in channels]
        modes = tuple(
            next(k for k, o in enumerate(atom) if (o.l, o.index) == (j, n - j - 1))
            for n in range(max(2, j + 1), 4)
        )
        options = {}
        if model == "g2":
            first = target_l.index(4)
            if set(target_l[first:]) != {4} or sum(o.l == 4 for o in atom) != 2:
                raise ValueError(
                    "Expected the two added g orbitals at the end of the target"
                )

            def eliminate(matrix, rhs):
                wave, check = projected_solve(matrix, rhs, first * generate.GREEN.ncut)
                output["checks"].append(check)
                return wave

            options["inner_solver"] = eliminate
        raw = scattering.partial(
            generate.GRID,
            atom,
            energy,
            j,
            poisson=generate.GREEN,
            direct_exchange=True,
            factorize=generate.FACTORIZE,
            pair_modes=modes,
            **options,
        )
        branch = output["models"][model] = {}
        visible = [
            c
            for c, (a, _) in enumerate(channels)
            if a in generate.LOW and atom[a].energy < total
        ]
        output["response"][model] = [
            {
                key: encode(v[visible] if key == "outgoing" else v)
                for key, v in r.items()
            }
            for r in raw["pair_response"]
        ]
        for label, coeff in strengths.items():
            spin_k = couplings("spin-matrix", coeff[None], j)[0]
            delta = np.stack(
                [
                    change(r, k)
                    for r, k in zip(raw["pair_response"], spin_k, strict=True)
                ]
            )
            result = outgoing(dict(raw, S=raw["S"] + delta), atom, generate.LOW, total)
            g_flux = [
                sum(
                    abs(complex(*v[2 + s])) ** 2
                    for v in result["open"]
                    if atom[v[0]].l == 4
                )
                for s in (0, 1)
            ]
            branch[label] = dict(
                columns=result["columns"],
                flux_defect=result["flux_defect"],
                g_open_flux=g_flux,
            )
        output["target"] = generate.low_target(max(cfg.inner, cfg.bound_radius))
        progress.report(i + 1, 2, "atomic targets")
    return output


def transfer(base, donors):
    """Add the on-shell difference at other energies to the held 34-orbital column."""
    out = []
    for i, (a, ell, s, t, born) in enumerate(base):
        amplitudes = np.array([s, t], dtype=float)
        for weight, small, large in donors:
            if len(small) != len(base) or len(large) != len(base):
                raise ValueError("Incomplete low-energy exit channels")
            if small[i][:2] != [a, ell] or large[i][:2] != [a, ell]:
                raise ValueError("Mismatched orbital or projectile channel")
            amplitudes += weight * (np.array(large[i][2:4]) - small[i][2:4])
        out.append([a, ell, *amplitudes.tolist(), born])
    return out


def shifted_response(held, donors, components):
    result = {key: decode(v) for key, v in held.items()}
    for key in components:
        for weight, old, new in donors:
            result[key] += weight * (decode(new[key]) - decode(old[key]))
    return result


def response_columns(here, donors, label, components):
    """Transport the change of a projected Green matrix, then solve the local interaction."""
    bare = transfer(
        here["models"]["34"]["coulomb"]["columns"],
        [
            (
                w,
                r["models"]["34"]["coulomb"]["columns"],
                r["models"]["g2"]["coulomb"]["columns"],
            )
            for w, r in donors
        ],
    )
    k = couplings("spin-matrix", np.array([here["strengths"][label]]), here["j"])[0]
    for spin in (0, 1):
        response = shifted_response(
            here["response"]["34"][spin],
            [
                (w, r["response"]["34"][spin], r["response"]["g2"][spin])
                for w, r in donors
            ],
            components,
        )
        delta = change(response, k[spin])
        for col, dz in zip(bare, delta, strict=True):
            col[2 + spin] = encode(complex(*col[2 + spin]) + dz)
    return bare


def anchors(energy):
    sources = [e for e in ENERGIES if e not in (energy, 54.4)]
    lower = [e for e in sources if e < energy]
    upper = [e for e in sources if e > energy]
    if not lower or not upper:
        return [(min(sources, key=lambda e: abs(e - energy)), 1.0)]
    a, b = max(lower), min(upper)
    return [(a, (b - energy) / (b - a)), (b, (energy - a) / (b - a))]


def polarimeter(run):
    reference = {
        int(r["angle"]): r for r in records.rows(readout.DATA / "ccc_2004.csv")
    }
    output = []
    for row in records.rows(readout.DATA / "stokes_2004.csv"):
        angle = int(row["angle"])
        pred = readout.intensities(run, 54.4, angle)
        keys = ("p1", "p2", "p3")
        pred = records.detector_stokes(*(pred[k] for k in keys))
        ref = records.detector_stokes(*(float(reference[angle][k]) for k in keys))
        for key, p, r in zip(("P1", "P2", "P3"), pred, ref, strict=True):
            obs, sigma = float(row[key]), float(row["se_" + key])
            output.append(
                dict(
                    angle=angle,
                    channel=key,
                    prediction=p,
                    observed=obs,
                    sigma=sigma,
                    signed_sigma=(p - obs) / sigma,
                    reference=r,
                    reference_sigma=(r - obs) / sigma,
                )
            )
    return output


def high_columns(high, energy):
    columns = {}
    for h in high:
        if (
            (h["model"], h["energy"]) != ("g2", energy)
            or set(h["sectors"]) != set(map(str, GROUPS[h["block"]]))
            or columns.keys() & h["sectors"].keys()
        ):
            raise ValueError("Mismatched g-orbital higher partial waves")
        for j, s in h["sectors"].items():
            if not max(s["flux_defect"]) <= 2e-6:
                raise ArithmeticError("Higher partial wave fails flux conservation")
            columns[j] = {"columns": s["columns"]}
    if set(columns) != set(map(str, range(3, 113))):
        raise ValueError("Incomplete higher partial waves")
    return columns


def compare(low, high, energy, donors, rows):
    reference = low[energy, 0]
    target = reference["target"]
    higher = high_columns(high, energy)
    result = {}
    for label in reference["models"]["g2"]:
        outcomes = result[label] = {}
        preparations = [("native", None, ()), ("no-low-return", [], ())]
        for name, weights in donors.items():
            preparations.append((name, weights, ()))
            if "response" in reference and label != "coulomb":
                preparations.extend(
                    (
                        (name + "-green", weights, ("green",)),
                        (
                            name + "-green-source-exit",
                            weights,
                            ("green", "incident", "outgoing"),
                        ),
                    )
                )
        for mode, weights, components in preparations:
            partials = dict(higher)
            for j in range(3):
                here = low[energy, j]["models"]
                if weights is None:
                    columns = here["g2"][label]["columns"]
                elif components:
                    columns = response_columns(
                        low[energy, j],
                        [(w, low[e, j]) for e, w in weights],
                        label,
                        components,
                    )
                else:
                    calibration = []
                    for e, w in weights:
                        if e == energy:
                            raise ValueError("Target energy leaked into transfer")
                        src = low[e, j]["models"]
                        calibration.append(
                            (
                                w,
                                src["34"][label]["columns"],
                                src["g2"][label]["columns"],
                            )
                        )
                    columns = transfer(here["34"][label]["columns"], calibration)
                partials[str(j)] = {"columns": columns}
            run = dict(
                settings={"lmax": 112}, target=target, partials={str(energy): partials}
            )
            by_angle, y = values(run, energy, rows)
            outcome = outcomes[mode] = score(y, rows, list(range(len(rows))))
            outcome["at_140"] = by_angle.get(140)
            if energy == 54.4:
                outcome["raw_polarimeter"] = polarimeter(run)
    return result


def reduce(energy, archive):
    recipes = (*TAIL, "hydrogen-ladder-low") if archive else (*TAIL, LOW)
    bundles, hashes = parents(
        recipes,
        revision_group=lambda p: (
            "old-tail" if "block" in p and float(p["energy"]) in (50.0, 54.4) else "new"
        ),
    )
    high, low = [], {}
    if archive:
        donors = {"from-50": [(50.0, 1.0)]}
    else:
        blend = anchors(energy)
        nearest = min(blend, key=lambda item: abs(item[0] - energy))[0]
        donors = {"from-nearest": [(nearest, 1.0)]}
        if len(blend) > 1:
            donors["interpolated"] = blend
    required = {energy} | {e for weights in donors.values() for e, _ in weights}
    for _, f in bundles:
        if "ladder-high.json" in f:
            high.append(f["ladder-high.json"])
        elif archive:
            r = f["ladder-low.json"]
            dest = low.setdefault(
                (r["energy"], r["j"]), dict(target=r["target"], models={})
            )
            dest["models"][r["model"]] = {
                "coulomb": {"columns": r["base"]},
                **{law: {"columns": v["columns"]} for law, v in r["checks"].items()},
            }
        else:
            r = f["g-return-low.json"]
            low[r["energy"], r["j"]] = r
    if set(low) != {(e, j) for e in required for j in range(3)} or any(
        set(r["models"]) != {"34", "g2"} for r in low.values()
    ):
        raise ValueError("Missing or unexpected low-energy preparations")
    table = packet("34", energy, dataset("hydrogen-detectors") / INPUTS)["rows"]
    return dict(
        energy=energy,
        donors=donors,
        inputs=hashes,
        measurements=table,
        comparisons=compare(low, high, energy, donors, table),
    )


def summary():
    bundles, hashes = parents(("hydrogen-g-return-score", "hydrogen-g-return-archive"))
    (archive,) = [
        f["g-return-archive.json"] for _, f in bundles if "g-return-archive.json" in f
    ]
    tests = {
        r["energy"]: r
        for _, f in bundles
        if (r := f.get("g-return-score.json")) is not None
    }
    if set(tests) != set(ENERGIES):
        raise ValueError("Missing scored energy")
    held = tests[54.4]
    if archive["measurements"] != held["measurements"]:
        raise ValueError(
            "The direct reference and elimination used different detector rows"
        )
    defects = {}
    for old, new in (("coulomb", "coulomb"), ("constant", "old-constant")):
        measured = np.array(archive["comparisons"][old]["native"]["predictions"])
        replay = np.array(held["comparisons"][new]["native"]["predictions"])
        defects[new] = float(max(abs(replay - measured) / (1 + abs(measured))))
    if max(defects.values()) > 1e-7:
        raise ArithmeticError(
            f"Native g-orbital detector differs from independent archive: {defects}"
        )
    scores = {}
    for e, r in tests.items():
        scores[e] = {}
        for label, models in r["comparisons"].items():
            native = np.array(models["native"]["signed_widths"])
            scores[e][label] = {}
            for mode, m in models.items():
                result = {
                    k: m[k]
                    for k in (
                        "priority_pass",
                        "priority_total",
                        "focal_pass",
                        "focal_total",
                    )
                }
                result["max_change_from_native_widths"] = float(
                    max(abs(native - m["signed_widths"]))
                )
                if m["at_140"]:
                    result["backward"] = {
                        k: m["at_140"][k] for k in ("two_s", "two_p", "s_over_p")
                    }
                if "raw_polarimeter" in m:
                    result["p3_25deg"] = next(
                        row
                        for row in m["raw_polarimeter"]
                        if (row["angle"], row["channel"]) == (25, "P3")
                    )
                scores[e][label][mode] = result
    return dict(inputs=hashes, archive_defects=defects, scores=scores)


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "summary":
        result = summary()
    elif mode == "low":
        energy = float(sys.argv[2])
        result = sector(energy, int(sys.argv[3]))
    elif mode in ("archive", "score"):
        result = reduce(float(sys.argv[2]), mode == "archive")
    else:
        raise ValueError(mode)
    evidence("g-return-" + mode, jsonable(result))
    verdict("diagnostic")
