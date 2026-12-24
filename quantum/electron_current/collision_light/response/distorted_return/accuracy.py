"""Finite calibration and detector bounds from the saved sectors, with no collision refit."""

if __name__ == "__main__":
    from simulator.job_budget import enter

    enter(exclusive=True)

from math import pi, sqrt
import numpy as np
from ... import generate, readout
from ..material_channels import capture
from ..spectral_target import solve
from . import model, spin


def at_energy(energy):
    folder = model.WORK / "collision" / "n34-r40"
    generate.initialize(solve.configuration(34, 40, folder))
    data = capture.read_sectors(34, folder, [energy], compare_old=False)
    direct = {"energy": energy}
    ss = model.FIELDS["channel"].sectors(34, direct, data)
    fit = model.load_fit(model.FIELDS["channel"])["primary"]
    g = fit["strength"]
    delta = max(abs(x - g) for x in fit["minimizer_enclosure"])
    finite = readout.archive(model.DATA / f"ion-34-{energy:g}.json")["laws"][
        "distorted"
    ]["finite"]
    ranges = []
    for s, tag in enumerate(("singlet", "triplet")):
        # Projecting onto the positive-energy subspace can only shorten the derivative.
        speed2 = 0.0
        for j, sec in ss[s].items():
            derivative = (pi / model.SCALE) * sec.eigen * sec.singlet
            speed2 += (
                pi
                * (2 * j + 1)
                / (2 * energy / readout.HARTREE_EV)
                * float(np.vdot(derivative, derivative).real)
            )
        radius = sqrt(speed2) * delta
        root = sqrt(finite[tag])
        ranges.append([max(0.0, root - radius) ** 2, (root + radius) ** 2])
    s, t = ranges
    window = [spin.asymmetry(s[0], t[1]), spin.asymmetry(s[1], t[0])]
    if not window[0] <= finite["asymmetry"] <= window[1]:
        raise ArithmeticError("Fitted asymmetry outside the calibration enclosure")
    return dict(
        strength_interval=fit["minimizer_enclosure"],
        maximum_delta_g=delta,
        singlet_bohr2=s,
        triplet_bohr2=t,
        asymmetry=window,
    )


def beam():
    energies = (55.4, 57.0, 58.6)
    flux = [
        readout.archive(model.DATA / f"ion-34-{e:g}.json")["laws"]["distorted"][
            "finite"
        ]
        for e in energies
    ]
    # Illustrate one three-point beam. Sum physical polarized yields before taking the ratio.
    weights = (0.25, 0.5, 0.25)
    rates = {
        s: sum(w * r[s] for w, r in zip(weights, flux, strict=True))
        for s in ("singlet", "triplet")
    }
    return dict(
        sampled_energies_eV=energies,
        finite=flux,
        arbitrary_positive_mixture=[
            min(r["asymmetry"] for r in flux),
            max(r["asymmetry"] for r in flux),
        ],
        example_incident_weights=weights,
        example_asymmetry=spin.asymmetry(**rates),
    )


if __name__ == "__main__":
    generate.save_json(
        model.DATA / "accuracy.json",
        dict(calibration={e: at_energy(e) for e in model.ION}, beam=beam()),
    )
