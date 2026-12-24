"""Forward helium quenching measurement on an independently predicted 2p width."""

from math import pi
from pathlib import Path
from typing import NamedTuple

from gravity.quantum_exchange.hydrogen_source import atom
from simulator.comparison import Reading, Score, paired_report, rows

from .plaquette import dipole

BOHR_M = float(atom.HBAR / (atom.ME * atom.C * atom.ALPHA))
# e a0 F / (Z h) in MHz, for He+ and F in volts per centimetre.
MHZ_PER_VCM = 1.602176634e-19 * BOHR_M * 100 / (2 * float(atom.H) * 1e6)
OPTICS = Path(__file__).parent / "data/quench_optics.csv"
# Additive 1992 finite-field corrections, with their sign for a forward reading.
HIGHER_LEVEL_OFFSET = -.14e-6
RESPONSE_ALLOWANCE = 1e-8


class Mixing(NamedTuple):
    asymmetry: float
    shift: complex
    shift_error_mhz: float


def stark(field, lamb, fine, tau_ns, spin=1):
    if tau_ns <= 0 or abs(spin) > 1:
        raise ValueError("Lifetime must be positive and spin polarization inside [-1, 1].")
    half = 250j / (pi * tau_ns)
    d1, d3 = lamb + half, lamb - fine + half
    v2 = (field * MHZ_PER_VCM)**2
    # In this disk the metastable root is isolated from both damped p levels.
    radius = 40
    a, b = abs(d1)-radius, abs(d3)-radius
    if min(a, b) <= 0 or v2*(3/a + 6/b) > radius:
        raise ValueError("Quenching field or splittings outside the weak-mixing disk.")
    q = v2*(3/a**2 + 6/b**2)
    if q >= 1:
        raise ValueError("The specified field does not certify a unique metastable root.")
    w = 0j
    for _ in range(10):
        old = w
        w = v2*(3/(d1+old) + 6/(d3+old))
    error = (q*abs(w-old) + 1e-12)/(1-q)
    rho = (d1+w)/(d3+w)
    asymmetry = -6 * spin * rho.imag / (4 - 2*rho.real + 7*abs(rho)**2)
    return Mixing(asymmetry, w, error)


def induced_rate(field, lamb, fine, tau_ns):
    """First-order quench rate used in the apparatus background transfer, in s^-1."""
    half = 250 / (pi*tau_ns)
    return (3*(field*MHZ_PER_VCM)**2 * 1e9/tau_ns *
            (1/(lamb**2+half**2) + 2/((lamb-fine)**2+half**2)))


def detector_ratio(asymmetry, field, anisotropy, corner=0):
    """Forward Table VII reading. Corner spans the shared two-error correction box."""
    speed = (2.543 + corner*.010)*1e6
    aperture = 1.001346 + corner*.000002
    background = (0.17 + corner*.02)*1e-6 * (492.2/field)**2
    background *= (1 + anisotropy/3) / (1 + .1181200/3)
    pressure = (4.87 + corner*1.61)*1e-6
    # Table VIII gives an additive asymmetry correction for the isotropic background.
    asym = (asymmetry-background)/(aperture*(1 + (1-anisotropy)*(speed/atom.C)**2))
    return (1+asym)/(1-asym) - pressure


def extra_width_control():
    """Conditional upper bound from the three 1992 ratios, allowing a shared loss of contrast."""
    data = [r for r in rows(OPTICS) if r["observable"] == "ratio"]
    longest = float(dipole(2).lifetime_ns.high)

    def lower(r, fraction):
        field, lamb, fine, anisotropy = (float(r[k]) for k in
                                          ("field_v_cm", "lamb_mhz", "fine_mhz", "anisotropy"))
        asym = stark(field, lamb, fine, longest/(1+fraction)).asymmetry
        return detector_ratio(asym + HIGHER_LEVEL_OFFSET - RESPONSE_ALLOWANCE, field, anisotropy, 2)

    def maximum_excess(fraction):
        return max((lower(r, fraction)-float(r["observed"])-2*float(r["error"]), r["campaign"])
                   for r in data)

    lo, hi = 0.0, 1.0
    if maximum_excess(lo)[0] >= 0 or maximum_excess(hi)[0] <= 0:
        raise ArithmeticError("The added-width threshold is not bracketed by the tested range.")
    for _ in range(38):
        mid = (lo + hi)/2
        if maximum_excess(mid)[0] > 0:
            hi = mid
        else:
            lo = mid
    return {"fraction_bracket": [lo, hi], "limiting_run": maximum_excess(hi)[1], "runs": [
        dict(campaign=r["campaign"], observed=float(r["observed"]), error=float(r["error"]),
             lower_ratio_at_lo=lower(r, lo), lower_ratio_at_hi=lower(r, hi),
             lower_ratio_doubled=lower(r, 1.0)) for r in data]}


def report(ratios=False):
    data = [r for r in rows(OPTICS) if r["observable"] == ("ratio" if ratios else "asymmetry")]
    readings = [Reading(r["campaign"] + ", " + r["field_v_cm"] + " V/cm",
                        float(r["observed"]), float(r["error"])) for r in data]
    emitter = dipole(2)
    lifetime = float(emitter.at_spacing_ns.low)
    finite, reference = [], []
    for r in data:
        field, lamb, fine = (float(r[k]) for k in ("field_v_cm", "lamb_mhz", "fine_mhz"))
        a = stark(field, lamb, fine, lifetime).asymmetry
        # Central 1992 higher-multipole and virtual-state contributions, Table VIII.
        if ratios:
            a += HIGHER_LEVEL_OFFSET
        for collection, centre in ((finite, a), (reference, float(r["reference_asymmetry"]))):
            # Conservative absolute allowance for refinement and numerical evaluation
            # of the three-level response. See quench.md for its range and scope.
            err = RESPONSE_ALLOWANCE if collection is finite else 0
            if ratios:
                anisotropy = float(r["anisotropy"])
                collection.append((detector_ratio(centre, field, anisotropy),
                                   detector_ratio(centre-err, field, anisotropy, 2),
                                   detector_ratio(centre+err, field, anisotropy, -2)))
            else:
                collection.append((centre, centre-err, centre+err))

    def score(collection):
        worst = max(max(abs(lo-r.value), abs(hi-r.value))/r.standard_error
                    for (_, lo, hi), r in zip(collection, readings, strict=True))
        return Score([v for v, _, _ in collection], worst <= 2, {"worst_absolute_quoted_errors": worst})

    source = " · ".join(dict.fromkeys(r["source"] for r in data))
    result = paired_report(
        "helium-quench-detector-ratios" if ratios else "helium-quench-asymmetry",
        source, "Every predicted reading, including its stated transfer interval, lies within two quoted errors.",
        "Published electromagnetic quenching asymmetries with the same apparatus transfer",
        "adjacent detector intensity ratio" if ratios else "signed optical asymmetry",
        readings, score(finite), score(reference), family="Atomic radiation",
    )
    for p, r, h, s in zip(result["comparison"]["points"], data, finite, reference, strict=True):
        p.update(source=r["source"], hajduch_bounds=list(h[1:]), standard_bounds=list(s[1:]))
    if ratios:
        result["extra_width_control"] = extra_width_control()
    return result
