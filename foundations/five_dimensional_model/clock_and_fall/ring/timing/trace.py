"""Transfer the 5.8 cm reference time traces to the six Figure 2 heights."""

import csv
from functools import cache
from math import copysign, factorial, fsum, hypot, sqrt
from pathlib import Path

from .. import phase, records

HERE = Path(__file__).parent
HEIGHT = .058
STRENGTH = phase.MASS * phase.G * phase.RECOIL_MASS / phase.HBAR
HALF_SPEED = 26 * phase.RECOIL
TIME_PIXEL = 1/122.55
PHASE_PIXEL = 1/155.04


@cache
def samples():
    with (HERE/'s1.csv').open(newline='') as stream:
        return [{k: v if k=='cloud' else float(v) for k,v in row.items()} for row in csv.DictReader(stream)]


def nearest(cloud, time):
    return min((r for r in samples() if r['cloud']==cloud), key=lambda r:abs(r['time_s']-time))


@cache
def flight_nodes(time, panels):
    grid = phase.gauss4(0,min(time,phase.T),panels)
    if time > phase.T:
        grid += phase.gauss4(phase.T,time,panels)
    return tuple((t-phase.T,HALF_SPEED*(phase.T-abs(t-phase.T)),w) for t,w in grid)


def apex_offset(delay):
    peak = copysign(min(phase.T, max(0.,abs(delay)-HALF_SPEED/phase.GRAVITY)),delay)
    return HALF_SPEED*(phase.T-abs(peak)) - phase.GRAVITY*(peak-delay)**2/2


def accumulated(time, delay, radius, baseline=0., arm=1, panels=32):
    origin = HEIGHT - apex_offset(delay) - baseline
    g2 = phase.GRAVITY/2
    return -STRENGTH*fsum(w/hypot(radius, origin + arm*split - g2*(u-delay)**2)
                          for u,split,w in flight_nodes(time,panels))


def increasing_root(f, left, right):
    if not f(left) <= 0 <= f(right):
        raise ValueError('The calibration is outside the stated search interval.')
    for _ in range(34):
        middle = (left+right)/2
        if f(middle) < 0:
            left = middle
        else:
            right = middle
    return (left+right)/2


def fixed_wire_timing(early, late):
    """Exclude delays by interval subdivision. Cover all upper apices inside the flight."""
    r = (phase.INNER+phase.OUTER)/2
    duration = phase.T+HALF_SPEED/phase.GRAVITY
    maximum_speed = phase.GRAVITY*(phase.T+duration)+HALF_SPEED
    complex_radius, panels = .002, 512
    assert complex_radius*(maximum_speed+phase.GRAVITY*complex_radius/2) < r/2
    gauss_error = (2*phase.T*STRENGTH*(2/r)*factorial(4)**4/(9*factorial(8)**2)
                   *(phase.T/panels/complex_radius)**8)
    max_kernel_slope = 2/(3*sqrt(3)*r**2)
    intervals = [(-duration,duration)]
    rejected = 0
    unresolved = []
    clearance = float('inf')
    while intervals:
        lo,hi = intervals.pop()
        middle, half = (hi+lo)/2, (hi-lo)/2
        for anchor in (early, late):
            t = anchor['time_s']
            calculated = accumulated(t,middle,r,panels=panels)
            # Envelope differentiation gives dz/d(delay) = g(u-u_peak).
            delay_pad = STRENGTH*(t+TIME_PIXEL)*(2*phase.GRAVITY*phase.T)*max_kernel_slope*half
            u = t-phase.T
            z = HEIGHT-apex_offset(middle)+HALF_SPEED*(phase.T-abs(u))-phase.GRAVITY*(u-middle)**2/2
            near_z = max(0.,abs(z)-maximum_speed*TIME_PIXEL)
            time_pad = STRENGTH*TIME_PIXEL/hypot(r,near_z)
            error = PHASE_PIXEL + time_pad + delay_pad + gauss_error + 1.e-7
            excess = abs(calculated-anchor['upper_rad']) - error
            if excess > .008:
                rejected += 1
                clearance = min(clearance,excess)
                break
        else:
            if half < .000001:
                unresolved.append((lo,hi))
            else:
                intervals.extend(((lo,middle),(middle,hi)))
    return dict(excluded=not unresolved,domain_s=[-duration,duration], rejected_intervals=rejected,
                unresolved_intervals=unresolved,minimum_separation_rad=None if unresolved else clearance,
                quadrature_bound_rad=gauss_error, time_reading_pad_s=TIME_PIXEL,
                phase_reading_pad_rad=PHASE_PIXEL)


@cache
def diagnose():
    early, late = [nearest('upper',t) for t in (.80,1.20)]
    end = nearest('upper',1.60)

    def delay_at(radius):
        return increasing_root(lambda d:accumulated(early['time_s'],d,radius)-early['upper_rad'],.08,.20)

    radius = increasing_root(lambda r:accumulated(late['time_s'],delay_at(r),r)-late['upper_rad'],.062,.087)
    delay = delay_at(radius)
    lower_anchor = nearest('lower',1.52)
    baseline = increasing_root(lambda b:accumulated(lower_anchor['time_s'],delay,radius,b)-lower_anchor['upper_rad'],.20,.32)
    rms, counts = {}, {}
    for b in (.24,baseline):
        for cloud in ('upper','lower'):
            for name,arm in (('upper',1),('lower',-1)):
                fitted_samples = (early, late, lower_anchor) if name=='upper' else ()
                errors = [accumulated(r['time_s'],delay,radius,b if cloud=='lower' else 0.,arm)-r[name+'_rad']
                          for r in samples() if r['cloud']==cloud and r not in fitted_samples]
                rms[('reported' if b==.24 else 'effective')+'_'+cloud+'_'+name] = sqrt(fsum(e*e for e in errors)/len(errors))
                counts[cloud+'_'+name] = len(errors)
    grouped = {r['height']:{} for r in records.calibrated_settings()}
    for row in records.calibrated_settings():
        grouped[row['height']][row['channel']] = [row['reference'], row['observed'], row['se']]
    transfer = []
    for height,targets in grouped.items():
        calculated = records.channels(phase.arm_phases(height,panels=32,delay=delay,baseline=baseline,
                                      potential=lambda z:1/hypot(radius,z)))
        transfer.append(dict(height_m=height, channels={name:{'finite':value,'standard':targets[name][0],
                           'observed':targets[name][1], 'statistical_se':targets[name][2],
                           'finite_minus_standard':value-targets[name][0]} for name,value in calculated.items()}))
    return dict(apex_delay_s=delay,wire_radius_m=radius,effective_baseline_m=baseline,
                calibration_samples=[early,late,lower_anchor],fixed_wire_timing=fixed_wire_timing(early,end),
                trace_rms_rad=rms,holdout_counts=counts,
                held_out_lower_lower_rms_rad=rms['effective_lower_lower'],figure2_transfer=transfer)


if __name__ == '__main__':
    import json
    print(json.dumps(diagnose(), indent=2, allow_nan=False))
