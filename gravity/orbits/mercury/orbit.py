"""Static smooth branch selected by the local curvature equations."""

import json
import csv
from datetime import datetime
from fractions import Fraction as F
from pathlib import Path

from gravity.orbits.finite_schwarzschild_orbit import advance_turns


DATA = Path(__file__).with_name("data")
E = F("0.20563593")
A = F("0.38709927") * 149597870700
M = F("1.32712440041279419e20") / 299792458**2
PERIOD_YEARS = F("0.2408467")
P = A * (1-E**2) / M
UNITS = 1296000 * 100 / PERIOD_YEARS


def field_ppn():
    """Integrate the vacuum curvature ratios, normalizing the mass by Newtonian motion."""
    records = json.loads((DATA / "field.json").read_text())
    ratios = [tuple(map(F, record["spherical_vacuum"])) for record in records]
    if len(ratios) != 2 or ratios[0] != ratios[1]:
        raise ValueError("The meshes disagree on spherical vacuum curvature.")
    radial_tide, tangential_tide, radial_space, angular_space = ratios[0]
    if 2*radial_space != -angular_space or radial_tide != -2*tangential_tide:
        raise ValueError("This exterior cannot use the inverse-radius vacuum solution.")
    exponent = -tangential_tide/radial_space  # lapse squared = (g^RR)^exponent
    if exponent != 1:
        raise ValueError("The remaining radial tidal equation fails on this branch.")
    # In isotropic radius the lapse squared has coefficients -2*nu and 2*nu²
    # in units of the spatial mass. The linear clock term fixes Newton's mass.
    up, down = 2*exponent, -2*exponent
    linear = (down-up)/2
    quadratic = (up*(up-1) + down*(down-1) - 2*up*down)/8
    newton_mass = -linear/2
    return quadratic/(2*newton_mass**2), 1/newton_mass


def precession(beta, gamma):
    """Leading central-mass excess azimuth in arcseconds per Julian century."""
    return UNITS * (2+2*gamma-beta) / P


def radial_vacuum_residual(mass, radius, quadratic):
    """Evaluate the radial edge projection for g^RR = s, lapse² = s + k(m/R)²."""
    m, r, k = map(F, (mass, radius, quadratic))
    if m <= 0 or r <= 2*m:
        raise ValueError("This test uses the static exterior of a positive mass.")
    s = 1-2*m/r
    lapse2 = s + k*(m/r)**2
    if lapse2 <= 0:
        raise ValueError("A static clock must have a positive squared lapse.")
    slope = 2*m/r**2 - 2*k*m**2/r**3
    return s*slope/(r*lapse2) - (1-s)/r**2


def spherical_advance():
    """Rational enclosure at representative turning radii, holding the inputs fixed."""
    lo, hi, _ = advance_turns(P, E, F("1e-18"))
    return UNITS*lo, UNITS*hi


def station_records(beta, gamma):
    """Exact relative ranges and station identifiers from the original JPL observations."""
    if gamma != 1 or beta not in (1, F(3, 2)):
        raise ValueError("Reintegrate and archive a trajectory for these PPN parameters.")
    candidate = "hajduch_roundtrip_s" if beta == 1 else "linear_clock_roundtrip_s"
    measured = {}
    for line in (DATA/"messenger.txt").read_text().splitlines():
        fields = line.split()
        if fields and fields[0] == "11":
            epoch = datetime.strptime(" ".join(fields[3:7]), "%Y %b %d %H:%M:%S").isoformat()
            measured[epoch, fields[1], fields[2]] = F(fields[7])/10**6
    with (DATA.parent/"results/ranges.csv").open() as f:
        for r in csv.DictReader(f):
            if r["utc"] < "2014-01-01":
                continue
            observed = measured[r["utc"], r["transmit"], r["receive"]]
            baseline = F(r["de430_roundtrip_s"])
            times = observed, F(r[candidate]), F(r["gr_roundtrip_s"])
            yield (r["utc"], r["transmit"], r["receive"]), [(t-baseline)*299792458/2 for t in times]


def forecast(beta, gamma):
    """Re-score propagated clock times against the original JPL observation file."""
    for (date, _, _), readings in station_records(beta, gamma):
        yield date, list(map(float, readings))
