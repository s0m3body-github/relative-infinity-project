"""Coherent two-path readout when the probability of taking the upper path is varied."""

import csv
from math import atan2, cos, fsum, hypot, log, pi, sqrt
from pathlib import Path

from simulator.comparison import Reading, Score, paired_report
from .. import phase

DATA = Path(__file__).with_name('population.csv')
SOURCE = 'https://doi.org/10.1103/PhysRevD.108.084038'


def field_interaction(edges, source, arm):
    """Cross work on a finite set of reciprocal links, in units with 4πG = 1."""
    return -sum(c*(source[i]-source[j])*(arm[i]-arm[j]) for i,j,c in edges)


def fringe_phase(probability, upper, lower):
    """Read the fringe angle at four analyzer settings. The unobserved offset cancels."""
    if not 0 < probability < 1:
        raise ValueError('Both paths must be populated to measure a fringe.')
    amplitude = sqrt(probability*(1-probability))
    readings = [.5 + amplitude*cos(upper-lower+theta) for theta in (0., pi/2, pi, 3*pi/2)]
    return atan2(readings[3]-readings[1], readings[0]-readings[2])


def report():
    with DATA.open(newline='') as stream:
        rows = [{key:float(v) for key,v in row.items()} for row in csv.DictReader(stream)]
    middle = rows[1]
    endpoints = [rows[0],rows[2]]
    shared = middle['statistical_se_rad']**2
    observations = [Reading(f"p = {r['upper_probability']:.2f} minus 0.50",
                        r['observed_rad']-middle['observed_rad'],
                        hypot(r['statistical_se_rad'],middle['statistical_se_rad'])) for r in endpoints]
    a,b = [o.standard_error**2 for o in observations]

    def score(key):
        prediction = [r[key]-middle[key] for r in endpoints]
        x,y = [v-o.value for v,o in zip(prediction, observations, strict=True)]
        chi2 = (b*x*x - 2*shared*x*y + a*y*y)/(a*b-shared**2)
        return Score(prediction, chi2 <= -2*log(.05), {'joint_chi2':chi2})

    # The analyzer zero is arbitrary. Set the lower arm phase to zero after
    # calculating the gravitational difference along all four gradiometer arms.
    absolute, _, _ = phase.arm_phases(.04, panels=512)
    for r in rows:
        r['finite_rad'] = fringe_phase(r['upper_probability'], absolute, 0)
    finite, standard, alternative = score('finite_rad'), score('standard_rad'), score('appendix2_rad')
    result = paired_report('stanford-path-population', SOURCE,
        'Two changes from the balanced splitter must fall inside the joint 95% Gaussian ellipse. '
        'The two statistical contrasts share the balanced reading, with independent errors on the three plotted points.',
        'Quantum-mechanical interferometer phase at fixed trajectories, Overstreet et al. Fig. 2',
        'rad', observations, finite, standard, family='Atom interferometry')
    weights = [1/r['statistical_se_rad']**2 for r in rows]
    xbar = fsum(w*r['upper_probability'] for r,w in zip(rows,weights))/fsum(weights)
    leverage = fsum(w*(r['upper_probability']-xbar)**2 for r,w in zip(rows,weights))
    slope = fsum(w*(r['upper_probability']-xbar)*r['observed_rad'] for r,w in zip(rows,weights))/leverage
    # Cauchy–Schwarz bounds the uncertainty of each difference for all
    # correlations compatible with the printed marginal statistical errors.
    pulls = [abs(pred-o.value)/(r['statistical_se_rad']+middle['statistical_se_rad'])
             for pred,o,r in zip(alternative.predictions,observations,endpoints,strict=True)]
    result.update(absolute_phases=rows, shared_covariance_rad2=shared,
                  covariance_rad2=[[a,shared],[shared,b]], slope_rad_per_unit_probability=slope,
                  slope_se_rad=1/sqrt(leverage), alternative_joint_chi2=alternative.metrics['joint_chi2'],
                  alternative_contrasts_rad=alternative.predictions, alternative_min_abs_z_any_correlation=pulls)
    return result
