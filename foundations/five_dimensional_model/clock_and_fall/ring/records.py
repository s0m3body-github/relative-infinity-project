"""Score the Stanford height settings and retain both the per-run and shared-position controls."""

import csv
from functools import cache
from math import fsum, hypot, sqrt

from simulator.comparison import Reading, Score, paired_report
from . import phase

SOURCE = 'https://doi.org/10.7910/DVN/O9IS7Y'
POSITION_SE = .005
NAMES = ('wide', 'upper', 'lower', 'beyond')
CRITERION = ('Each pooled height and channel must lie within twice the quadrature sum of its '
             'statistical error and its predicted phase uncertainty from the independent 5 mm '
             'source-position calibration. Each channel uses a pointwise test.')


def channels(triple):
    wide, upper, lower = triple
    return dict(zip(NAMES, (wide, upper, lower, wide-(upper+lower)/2), strict=True))


@cache
def calibrated_settings(relative_speed=phase.BRAGG_DRIFT):
    with (phase.HERE/'reference.csv').open(newline='') as stream:
        trace = {float(row['height_m']): row for row in csv.DictReader(stream)}
    runs = phase.readings()
    settings = []
    for group in phase.reductions(runs):
        h = group['height']
        local = channels(phase.arm_phases(h, panels=512, relative_speed=relative_speed))
        gx = channels(phase.arm_phases(h, potential=phase.transverse_gradient, relative_speed=relative_speed))
        gz = channels(phase.arm_phases(h, potential=phase.vertical_gradient, relative_speed=relative_speed))
        for channel in NAMES:
            if channel == 'beyond':
                observed, se = group['beyond'], group['beyond_error']
            else:
                repeated = [r for r in runs if r.height == h]
                weights = [1/getattr(r, channel+'_error')**2 for r in repeated]
                observed = fsum(w*getattr(r, channel) for w,r in zip(weights,repeated))/fsum(weights)
                se = 1/sqrt(fsum(weights))
            low, high = (float(trace[h][channel+'_'+k]) for k in ('low', 'high'))
            settings.append(dict(height=h, channel=channel, observed=observed, se=se,
                                 local=local[channel], reference=(low+high)/2, trace=[low,high],
                                 gradient=[gx[channel], gz[channel]],
                                 local_position_se=POSITION_SE*hypot(gx[channel], gz[channel]),
                                 reference_position_se=(high-low)/2))
    return settings


def shared_position_chi2(rows):
    """rᵀ(D+JJᵀ)⁻¹r for two independent shared Cartesian survey errors."""
    a = c = 1.
    b = v = w = base = 0.
    for row in rows:
        ex, ez = [POSITION_SE*g/row['se'] for g in row['gradient']]
        residual = (row['local']-row['observed'])/row['se']
        a += ex*ex
        b += ex*ez
        c += ez*ez
        v += ex*residual
        w += ez*residual
        base += residual**2
    return base - (c*v*v-2*b*v*w+a*w*w)/(a*c-b*b)


def report(case, names, relative_speed=phase.BRAGG_DRIFT):
    rows = [r for r in calibrated_settings(relative_speed) if r['channel'] in names]

    def compare(key):
        zs = [(r[key]-r['observed'])/hypot(r['se'],r[key+'_position_se']) for r in rows]
        largest = max(map(abs, zs))
        return Score([r[key] for r in rows], largest <= 2, {'max_abs_z': largest}), zs

    (local, local_z), (standard, standard_z) = compare('local'), compare('reference')
    observations = [Reading(f"{r['height']:+.9f} m {r['channel']}", r['observed'], r['se']) for r in rows]
    result = paired_report(case, SOURCE, CRITERION,
                           'Overstreet et al. semiclassical phase, published Fig. 2 ribbon',
                           'rad (narrow channels scaled by 13)', observations, local, standard,
                           family='Atom interferometry')
    for i,(r,p) in enumerate(zip(rows,result['comparison']['points'])):
        p.update(hajduch_z=local_z[i], standard_z=standard_z[i],
                 hajduch_position_se=r['local_position_se'], standard_band=r['trace'],
                 hajduch_position_gradient_rad_per_m=r['gradient'])
    result['shared_position_chi2'] = shared_position_chi2(rows)
    result['calibration'] = dict(source_mass_kg=phase.MASS, position_se_m=POSITION_SE,
                                 apex_delay_s=phase.APEX_DELAY, baseline_m=.24,
                                 relative_speed_m_s=relative_speed, G=phase.G,
                                 gravity_m_s2=phase.GRAVITY, half_angle_deg=85., pulse_spacing_s=phase.T)
    result['quadrature_bounds_rad'] = dict(zip(NAMES, phase.phase_quadrature_bounds(512)))
    result['individual_runs'] = []
    for run in phase.readings():
        row = dict(height_m=run.height, run=run.number, comparison={})
        for r in rows:
            if r['height'] != run.height:
                continue
            channel = r['channel']
            if channel == 'beyond':
                single, = phase.reductions([run]); y, e = single['beyond'], single['beyond_error']
            else:
                y, e = getattr(run,channel), getattr(run,channel+'_error')
            row['comparison'][channel] = dict(observed=y, statistical_se=e,
                                              hajduch_minus_observed=r['local']-y,
                                              standard_minus_observed=r['reference']-y)
        result['individual_runs'].append(row)
    return result


def wide():
    return report('stanford-ring-wide', ('wide',), phase.INCOMING_DRIFT)


def narrow_report(case, relative_speed):
    from .placement import upper_control
    result = report(case, ('upper', 'lower'), relative_speed)
    p = next(p for p in result['comparison']['points'] if p['setting']=='+0.043118634 m upper')
    low, high = p['observed']-2*p['observed_se'], p['observed']+2*p['observed_se']
    certificate = upper_control(relative_speed)
    result['bounded_position_control'] = dict(
        setting='4.31 cm upper, one 5 mm placement allowance and two statistical errors',
        measured_interval_rad=[low,high], reference_interval_rad=p['standard_band'],
        candidate_certificate=certificate,
        candidate_excluded=certificate['interval_rad'][0]>high or certificate['interval_rad'][1]<low,
        reference_inside=p['standard_band'][0]<=high and low<=p['standard_band'][1])
    return result


def narrow():
    return narrow_report('stanford-ring-narrow', phase.INCOMING_DRIFT)


def beyond():
    return report('stanford-ring-beyond', ('beyond',), phase.INCOMING_DRIFT)


def bragg_wide():
    return report('stanford-ring-bragg-wide', ('wide',), phase.BRAGG_DRIFT)


def bragg_narrow():
    from .timing.survey import two_readings
    result = narrow_report('stanford-ring-bragg-narrow', phase.BRAGG_DRIFT)
    result['common_transverse_position'] = two_readings()
    return result


def bragg_beyond():
    return report('stanford-ring-bragg-beyond', ('beyond',), phase.BRAGG_DRIFT)
