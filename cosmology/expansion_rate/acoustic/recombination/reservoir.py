"""Pay for a change in electron rest energy and test photon heating with COBE/FIRAS."""

import json
from math import expm1, sqrt, tanh

from gravity.static_fields.finite_gravity import rational
from quantum.electron_current.field_analysis import dot, solve
from simulator.comparison import Reading, Score, paired_report

from .records import HERE


def electron_content(helium):
    """Electrons per atomic mass unit and per nucleon in the post-transition H/He mix."""
    helium = rational(helium)
    hydrogen = (1 - helium) / rational("1.007825")
    helium_atoms = helium / rational("4.002603")
    electrons = hydrogen + 2 * helium_atoms
    return electrons, electrons / (hydrogen + 4 * helium_atoms)


def release(q, baryon, helium, redshift=50):
    q, baryon, helium, redshift = map(rational, (q, baryon, helium, redshift))
    electrons, per_nucleon = electron_content(helium)
    change = (q - 1) * rational("510.99895")
    fraction = (
        (q - 1)
        * rational(".000548579909")
        * electrons
        * baryon
        / (rational(".00002472979281") * (1 + redshift))
    )
    return {
        "keV_per_electron": change,
        "keV_per_nucleon": change * per_nucleon,
        "delta_rho_over_photons": fraction,
        "y_if_all": fraction / 4,
    }


# Fixsen et al. section 3.3, the measured correlation at integer spectral-channel separations.
CORRELATIONS = (
    1.0,
    0.176,
    -0.203,
    0.145,
    0.077,
    -0.005,
    -0.022,
    0.032,
    0.053,
    0.025,
    -0.003,
    0.007,
    0.029,
    0.029,
    0.003,
    -0.002,
    0.016,
    0.020,
    0.011,
    0.002,
    0.007,
    0.011,
    0.009,
    0.003,
    -0.004,
    -0.001,
    0.003,
    0.003,
    -0.001,
    -0.003,
    0.0,
    0.003,
    0.009,
    0.015,
    0.008,
    0.003,
    -0.002,
    0.0,
    -0.006,
    -0.006,
    0.0,
    0.002,
    0.008,
)


def fit_monopole():
    rows = [
        list(map(float, s.split()))
        for s in (HERE / "firas_monopole_spec_v1.txt").read_text().splitlines()
        if s.strip() and not s.startswith("#")
    ]
    basis, data, errors = [], [], []
    for wavenumber, _, residual, error, galaxy in rows:
        nu = wavenumber * 299792458 * 100
        x = 6.62607015e-34 * nu / (1.380649e-23 * 2.725)
        # T dB/dT in kJy/sr. Columns fit microkelvin, galaxy amplitude and micro-y.
        thermal = (
            2
            * 6.62607015e-34
            * nu**3
            / 299792458**2
            / expm1(x)
            * 1e23
            * x
            / (-expm1(-x))
        )
        basis.append([thermal / 2.725e6, galaxy, thermal * (x / tanh(x / 2) - 4) / 1e6])
        errors.append(error)
        data.append(residual)
    cov = [
        [a * b * CORRELATIONS[abs(i - j)] for j, b in enumerate(errors)]
        for i, a in enumerate(errors)
    ]
    transformed = list(
        zip(*solve(cov, [[*row, y] for row, y in zip(basis, data, strict=True)]))
    )
    columns = list(zip(*basis))
    normal = [[dot(a, b) for b in transformed[:3]] for a in columns]
    rhs = [[dot(a, transformed[3]), int(i == 2)] for i, a in enumerate(columns)]
    coeff = solve(normal, rhs)
    return {
        "channels": len(rows),
        "y_micro": coeff[2][0],
        "statistical_error_micro": sqrt(coeff[2][1]),
        "temperature_uK": coeff[0][0],
        "galaxy_amplitude": coeff[1][0],
    }


def report():
    model = json.loads((HERE / "forecasts.json").read_text())["galaxy electron"]
    y = model["central"]["y_if_all"] * 1e6
    sigma = model["input_errors"]["y_if_all"] * 1e6
    background = (
        1.77  # Hill et al. 2015, fiducial late structure, IGM and reionization.
    )

    def forecast(added, error):
        prediction = background + added
        return Score(
            [prediction],
            prediction - 1.96 * error <= 15,
            {
                "predicted_micro_y": prediction,
                "added_micro_y": added,
                "external_error_micro_y": error,
                "original_limit_micro_y": 15.0,
                "late_background_micro_y": background,
                "recent_fit_residual_micro_y": prediction - 1.2,
            },
        )

    result = paired_report(
        "firas-electron-energy",
        "https://doi.org/10.1086/178173",
        "Allow 1.96 external standard uncertainties and compare the nonnegative y forecast with the original 95% limit of 15 micro-y.",
        "Ordinary electron with standard late Compton heating",
        "micro-y",
        [Reading("FIRAS mean Compton y", -1.0, 6.0)],
        forecast(y, sigma),
        forecast(0.0, 0.0),
        family="Thermal Compton scattering",
    )
    result["same_sky_checks"] = {
        "table_4_fit": fit_monopole(),
        "recent_fit_micro_y": 1.2,
        "recent_se_micro_y": 2.0,
        "recent_upper_micro_y": 5.2,
        "central_fraction_original": 15 / y,
        "central_fraction_recent": 5.2 / y,
        "central_fraction_weaker_foreground": 31 / y,
        "joint_fraction_bound_gaussian": (1.2 + 1.96 * 2) / (y - 1.96 * sigma),
    }
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
