"""One calibrated collision, one photon detector, and independent absolute brightness scales."""

from functools import cache
from itertools import product
from . import cascade, detector, emission, figures, scale
from ... import readout
from .. import mixture
from ..material_channels import measurements, model
from ..orbital_mixing import ccc, quench
from simulator.comparison import Reading, Score, paired_report

RATIO = "hydrogen-prompt-delayed-ratio"
CCC_RATIO = "hydrogen-prompt-delayed-ccc"
POLARIZATION = "hydrogen-prompt-polarization"
OPTICAL = "hydrogen-optical-2p-scale"
CASES = (RATIO, CCC_RATIO, POLARIZATION, OPTICAL)
OTT = "Ott, Kauppila and Fite (1970), Phys. Rev. A 1, 1089, Fig. 5, doi:10.1103/PhysRevA.1.1089"
RATIO_SOURCE = "Kauppila, Ott and Fite (1970), Phys. Rev. A 1, 1099, Eq. 8 and Fig. 4, doi:10.1103/PhysRevA.1.1099"
JAMES = "James et al. (1997), Phys. Rev. A 55, 1069, Tables II and III, doi:10.1103/PhysRevA.55.1069"
FRACTION = 0.02
QUENCH_POL = -0.323


@cache
def prediction(count, kind, g, energy, order=512):
    pop = detector.populations(count, kind, g, energy, order)
    return from_populations(pop, energy)


def from_populations(pop, energy):
    q = {key: detector.total(v) for key, v in pop.items()}
    models = {}
    for name, eta in [
        ("instant", 1.0),
        ("fine_only", 1 / 3),
        ("spin", emission.retention()),
    ]:
        direct, side = emission.direct(*pop["2p"], eta)
        prompt = sum(emission.prompt_parts(side, FRACTION))
        quench_q = q["2s"] + quench.CASCADE * q["3p"]
        models[name] = dict(
            polarization=(1 - FRACTION) * direct,
            direct_polarization=direct,
            direct_side=side,
            prompt=prompt,
            ratio=emission.count_ratio(quench_q, prompt, QUENCH_POL),
        )
    out = dict(integrated=q, populations=pop, models=models)
    if energy in (55, 100, 200):
        side = models["spin"]["direct_side"]
        # The n=3 daughter yields of this collision, followed by independently supplied higher parents.
        n3_s = cascade.destinations(3, 1)[1] * q["3p"]
        n3_p = q["3s"] + q["3d"]
        out["cascade"] = {}
        for limit in (3, 4, 6, 9, 10):
            extra = (
                cascade.feed(energy, 4, limit)
                if limit >= 4
                else dict(metastable=0.0, prompt=0.0)
            )
            s, p = n3_s + extra["metastable"], n3_p + extra["prompt"]
            numerator = q["2s"] + s
            out["cascade"][str(limit)] = dict(
                metastable_feed=s,
                prompt_feed=p,
                side_fraction=p / (side + p),
                ratio=emission.count_ratio(numerator, side + p, QUENCH_POL),
                dipole_orientation_range=[
                    emission.count_ratio(numerator, side + factor * p, QUENCH_POL)
                    for factor in (1.5, 0.75)
                ],
            )
        out["quench_polarization_range"] = [
            emission.count_ratio(quench_q, models["spin"]["prompt"], qpol)
            for qpol in (-0.32, -0.28)
        ]
    return out


def ccc_ratio(energy):
    pdata = figures.observations("polarization")
    controls = [pdata[a] for a in ((50, 60) if energy == 55 else (energy,))]
    central = sum(r["observed"] for r in controls) / len(controls)
    pol_bounds = [
        min(2 * r["lower"] - r["observed"] - 3 * r["extraction"] for r in controls),
        max(2 * r["upper"] - r["observed"] + 3 * r["extraction"] for r in controls),
    ]
    values = ccc.interpolation(energy)

    def ratio(cross, p, pq):
        # The measured inclusive polarization equals (1-f) times the direct polarization.
        return (
            (cross["2s"] + quench.CASCADE * cross["3p"])
            * (1 - FRACTION - p / 3)
            / ((1 - pq / 3) * cross["2p"])
        )

    alternate = [
        ratio(q, p, pq)
        for q, p, pq in product(
            [values["linear"], values["loglog"], *values["endpoints"]],
            pol_bounds,
            [QUENCH_POL, -0.32, -0.28],
        )
    ]
    return dict(
        reference=ratio(values["linear"], central, QUENCH_POL),
        bracket=values["bracket"],
        reference_input_range=[min(alternate), max(alternate)],
        prompt_polarization=central,
        prompt_polarization_range=pol_bounds,
        polarization_energies=[r["energy"] for r in controls],
    )


def optical_details(count, kind, g):
    v54 = prediction(count, kind, g, 54.4)["integrated"]["2p"]
    v200 = prediction(count, kind, g, 200)["integrated"]["2p"]
    return optical_inputs(v54, v200)


def optical_inputs(v54, v200):
    j = scale.table()
    lower, upper = j["II", 54.20], j["II", 56.15]
    at54 = [a + (b - a) * (0.20 / 1.95) for a, b in zip(lower, upper, strict=True)]
    return dict(
        **scale.compatibility(),
        adjacent_scan_eV=[54.20, 56.15],
        linear_scan_at_54_4=at54,
        fit_200=j["III", 200][0],
        scan_200=j["II", 200],
        predicted_200=v200,
        finite_ratio_200_to_54=v200 / v54,
        optical_fit_ratio=j["III", 200][0] / j["III", 54.4][0],
        optical_scan_ratio=j["II", 200][0] / at54[0],
        ccc_ratio_200_to_54=ccc.interpolation(200)["linear"]["2p"]
        / ccc.interpolation(54.4)["linear"]["2p"],
    )


def optical_report(case, finite, details):
    observed = details["james"]
    reference = ccc.interpolation(54.4)["linear"]["2p"]

    def scaled(value):
        diff = value / observed - 1
        return Score(
            [value],
            abs(diff) <= 0.10,
            dict(fractional_deviation=diff, absolute_scale_allowance=0.10),
        )

    r = paired_report(
        case,
        JAMES + ", " + ccc.SOURCE + ", " + mixture.SOURCE,
        "Direct 2p integral at 54.4 eV within the published estimated 10% absolute normalization of the preferred optical fit.",
        "Curtin convergent close coupling, linear interpolation of tabulated 1s to 2p cross sections",
        "Bohr radii squared",
        [Reading("54.4 eV, direct 2p", observed)],
        scaled(finite),
        scaled(reference),
        family="Electron–hydrogen collisions",
    )
    r["absolute_calibration"] = details
    point = r["comparison"]["points"][0]
    point.update(
        acceptance_lower=0.90 * observed,
        acceptance_upper=1.10 * observed,
        ccc_bracket_eV=ccc.interpolation(54.4)["bracket"],
    )
    return r


@cache
def report(case):
    if case not in CASES:
        raise ValueError(case)
    count, kind = 34, "mixed"
    g = measurements.calibration(count, kind)
    if case == OPTICAL:
        details = optical_details(count, kind, g)
        finite = prediction(count, kind, g, 54.4)["integrated"]["2p"]
        r = optical_report(case, finite, details)
    else:
        polar = case == POLARIZATION
        rows = [
            figures.observations("polarization" if polar else "ratio")[e]
            for e in ((50, 100, 200) if polar else (55, 100, 200))
        ]
        values = [prediction(count, kind, g, row["energy"]) for row in rows]
        field = "polarization" if polar else "ratio"
        finite = [v["models"]["spin"][field] for v in values]
        if polar:
            theory = "Plane-wave Born excitation of exact 1s and 2p hydrogen with the same spin evolution and 2% directional cascade"
            source = OTT
            reference = [
                (1 - FRACTION)
                * emission.direct(
                    *readout.archive(detector.DATA / f"magnetic34-{r['energy']}.json")[
                        "hydrogen_born"
                    ]["512"],
                    emission.retention(),
                )[0]
                for r in rows
            ]
        elif case == CCC_RATIO:
            theory = "Curtin convergent close coupling, conditioned on the independent Ott prompt polarization and reported cascade"
            source = ", ".join((RATIO_SOURCE, OTT, ccc.SOURCE))
            reference = [ccc_ratio(row["energy"])["reference"] for row in rows]
        else:
            theory = "Born cross sections with experimental polarizations, solid curve in Kauppila, Ott and Fite, Fig. 4"
            source = RATIO_SOURCE
            reference = [row["reference"] for row in rows]
        r = paired_report(
            case,
            source + ", " + mixture.SOURCE,
            "All three readings within two side-specific plotted statistical widths at the nominal beam settings.",
            theory,
            "polarization fraction" if polar else "delayed / prompt photon count",
            [
                Reading(
                    f"{q['energy']} eV", q["observed"], (q["upper"] - q["lower"]) / 2
                )
                for q in rows
            ],
            measurements.score(finite, rows),
            measurements.score(reference, rows),
            family="Electron–hydrogen collisions",
        )
        for p, row, v in zip(r["comparison"]["points"], rows, values, strict=True):
            e = row["energy"]
            lo, hi = (
                2 * row["lower"] - row["observed"],
                2 * row["upper"] - row["observed"],
            )
            guard = 3 * row["extraction"]
            p.update(
                acceptance_lower=lo,
                acceptance_upper=hi,
                observed_lower=row["lower"],
                observed_upper=row["upper"],
                plotted_energy=row["plotted_energy"],
                horizontal_pixel_range=row["horizontal_pixel_range"],
                extraction=row["extraction"],
                finite_bars=mixture.signed_error(p["hajduch"], row),
                reference_bars=mixture.signed_error(p["standard"], row),
                finite_inside_all_pixel_choices=lo + guard
                <= p["hajduch"]
                <= hi - guard,
                instant=v["models"]["instant"][field],
                fine_only=v["models"]["fine_only"][field],
                quadrature_change=prediction(count, kind, g, e, 144)["models"]["spin"][
                    field
                ]
                - p["hajduch"],
            )
            if not polar:
                p.update(
                    cascade=v["cascade"],
                    quench_polarization_range=v["quench_polarization_range"],
                )
            if case == CCC_RATIO:
                p.update(ccc_ratio(e))
            elif case == RATIO:
                p["reference_input_range"] = [
                    p["standard"] + s * row["reference_extraction"] for s in (-1, 1)
                ]
            if "reference_input_range" in p:
                bottom, top = p["reference_input_range"]
                p["reference_inside_all_input_and_pixel_choices"] = (
                    lo + guard <= bottom <= top <= hi - guard
                )
    r["material_calibration"] = dict(
        orbitals=count,
        kind=kind,
        strength=g,
        energy_eV=100,
        method="25-angle mixed-hydrogen collision fit on the independent helium intensity scale",
    )
    if case != OPTICAL:
        r["detector_calibration"] = dict(
            prompt_directional_cascade=FRACTION,
            quench_3p_coefficient=quench.CASCADE,
            quench_polarization=QUENCH_POL,
            measured_quench_polarization=[-0.30, 0.02],
            spin_retention=emission.retention(),
            integration_lifetimes=24.0,
            lifetime_ns=1.596,
            fine_MHz=10969.0,
            hyper_MHz=[59.2, 23.65],
        )
    return r


def controls():
    return {
        str(n): {
            k: {
                str(e): prediction(n, k, measurements.calibration(n, k), e)
                for e in (50, 54.4, 55, 100, 200)
            }
            for k in ("raw", "coulomb", *model.DIPOLE_CONTACTS)
        }
        for n in (34, 36)
    }


if __name__ == "__main__":
    import json
    from argparse import ArgumentParser
    from pathlib import Path

    p = ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.parse_args().output.write_text(
        json.dumps(controls(), indent=2, allow_nan=False) + "\n"
    )
