"""Use one actual lateral position for two Stanford measurements, with no second survey allowance."""

import json
from functools import cache
from math import acos, cos, expm1, factorial, fsum, pi

from .. import phase, records
from . import trajectories

TARGETS = ((-.002758772, 'wide'), (.089483193, 'upper'))
TIME_PANELS = 512
ANGLE_PANELS = 16
NODES = 7


@cache
def paths(height, channel):
    path = []
    for w, split, centre, baseline in phase.time_samples(height, TIME_PANELS):
        if channel == 'upper':
            centre += split
            split /= 13
        upper, lower = centre+split, centre-split
        path.append((w,upper,lower,upper-baseline,lower-baseline))
    return path


def reading(target, kernel):
    strength = phase.RECOIL_MASS*phase.G*phase.MASS/phase.HBAR
    scale = 13 if target[1]=='upper' else 1
    return -scale*strength*fsum(w*((kernel(a)-kernel(b))-(kernel(c)-kernel(d)))
                                for w,a,b,c,d in paths(*target))


def quadrature_error(span, scale):
    ri, ro = phase.INNER, phase.OUTER
    time_radius, radial_radius, angle_radius = .003, ri/2, .4
    max_speed = phase.GRAVITY*(phase.T+abs(phase.APEX_DELAY))+30*phase.RECOIL
    assert time_radius*(max_speed+phase.GRAVITY*time_radius/2) < ri/2
    assert 2*ro*span*expm1(angle_radius) < ri**2/2
    radial_weight = 2*(ro+radial_radius)/(ro+ri)
    weight = 4*2*phase.T*scale*phase.RECOIL_MASS*phase.G*phase.MASS/phase.HBAR
    gauss = factorial(4)**4/(9*factorial(8)**2)
    error = weight*2/ri*gauss*((phase.T/TIME_PANELS/time_radius)**8
                    + radial_weight*((ro-ri)/radial_radius)**8
                    + (2*trajectories.ANGLE/ANGLE_PANELS/angle_radius)**8)
    return weight, error


@cache
def two_readings():
    left = trajectories.offset_for_clearance(.075, phase.INNER)
    span = -left
    seven = trajectories.offset_for_clearance(.070, phase.INNER)
    data = {(r['height'],r['channel']):r for r in records.calibrated_settings()}
    angles = [(j+.5)*pi/NODES for j in range(NODES)]
    offsets = [(left+span*cos(angle))/2 for angle in angles]
    observables = []
    boxes = 512
    for target in TARGETS:
        row = data[target]
        nodes = [reading(target,trajectories.sector(x,panels=ANGLE_PANELS)) for x in offsets]
        coeff = [fsum(nodes)/NODES] + [2/NODES*fsum(v*cos(k*t) for v,t in zip(nodes,angles))
                                       for k in range(1,NODES)]
        weight, error = quadrature_error(span, 13 if target[1]=='upper' else 1)
        # Multipole bound on the Nth horizontal derivative divided by N!.
        # The product of distances from the Chebyshev roots has sup norm 2(span/4)^N.
        remainder = (2*weight/phase.INNER)*(span/(4*phase.INNER))**NODES
        node_allowance = (2*NODES-1)*(error+1.e-6)
        # |T'_k| <= k² throughout the normalized interval [-1,1].
        box_allowance = fsum(k*k*abs(c) for k,c in enumerate(coeff))/boxes
        y7 = reading(target,trajectories.sector(seven,panels=ANGLE_PANELS))
        observables.append(dict(height_m=target[0], channel=target[1], measured_rad=row['observed'],
            statistical_se_rad=row['se'], reference_rad=row['reference'], seven_cm_rad=y7,
            coefficients_rad=coeff, node_quadrature_error_rad=error, node_arithmetic_allowance_rad=1.e-6,
            interpolation_remainder_rad=remainder, propagated_node_allowance_rad=node_allowance,
            box_allowance_rad=box_allowance,
            total_allowance_rad=remainder+node_allowance+box_allowance+1.e-8))
    excesses, pulls = [], []
    for j in range(boxes):
        t = acos(2*(j+.5)/boxes-1)
        deviations = [abs(fsum(c*cos(k*t) for k,c in enumerate(r['coefficients_rad']))-r['measured_rad'])
                      - r['total_allowance_rad'] for r in observables]
        excesses.append(max(d-2*r['statistical_se_rad'] for d,r in zip(deviations,observables)))
        pulls.append(max(d/r['statistical_se_rad'] for d,r in zip(deviations,observables)))
    return dict(candidate_excluded=min(excesses)>0, minimum_excess_rad=min(excesses),
                minimum_worst_statistical_pull=min(pulls),
                reference_inside=all(abs(r['reference_rad']-r['measured_rad'])<=2*r['statistical_se_rad']
                                     for r in observables), offset_interval_m=[left,0.], boxes=boxes,
                seven_cm_offset_m=seven, seven_cm_sigma=[(r['seven_cm_rad']-r['measured_rad'])/r['statistical_se_rad']
                                                        for r in observables], observables=observables)


if __name__ == '__main__':
    print(json.dumps(two_readings(), indent=2, allow_nan=False))
