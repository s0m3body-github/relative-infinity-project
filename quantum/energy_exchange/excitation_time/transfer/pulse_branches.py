"""Near a reflection zero, can two different pulse fits describe the same voltages?"""
from functools import lru_cache
import sys
import unittest
import numpy as np
from scipy.optimize import curve_fit
from rip_queue.science import evidence, verdict
from . import microwave as m, scan_input, joint_pulse as jp, receiver, budget
from .voltage import watts, rms

PRIMARY = (0, 1, 123, 124)
OPERATORS = ('legacy','multi','energy')


def fits(t, y, w, base):
    """Repeat the registered start and add two narrow starts, with identical bounds."""
    height = max(y)
    def wave(t, a, mid, s, floor):
        return a*np.exp(-.5*((t-mid)/s)**2)+floor
    times, data = t[::4], y[::4]
    def trial(mid, sigma):
        pars,_ = curve_fit(wave,times,data,p0=[height,mid,sigma,0.],
                           bounds=([0.,-2.,.15*w,-height],[5*height,2.,3*w,height]),
                           max_nfev=800)
        return rms(wave(times,*pars)-data), float(pars[1]*1000-base)
    old = trial(0.,w)
    answers = [old,trial(-.8*w,.42*w),trial(.8*w,.42*w)]
    best = min(answers)
    other = min((v for v in answers if abs(v[1]-best[1])>50),default=None)
    return dict(legacy=old[1],multi=best[1],legacy_error=old[0],error=best[0],
                separation_ns=abs(best[1]-other[1]) if other else 0.,
                other_gap=other[0]-best[0] if other else None)


def readings(t,w,trace,ref):
    base=fits(t,ref,w,0.)
    def centroid(volts):
        return float(1000*(t@(volts**2))/np.sum(volts**2))
    zero=centroid(ref)
    out=[]
    for y in trace:
        f=fits(t,y,w,base["legacy"])
        f["multi"]+=base["legacy"]-base["multi"]
        out.append(dict(f,energy=centroid(y)-zero))
    return out


@lru_cache(None)
def controls():
    t,p,measured,authors,_=scan_input.maps()
    t0,w,a,_,_=m.calibration(2)
    ref=a*np.exp(-.5*((t-t0)/w)**2)
    powers,_,_,timing,width=budget.sweep()
    indices=np.array([np.argmin(abs(p-x)) for x in powers])
    np.testing.assert_allclose(p[indices],powers,atol=.02)
    return (t,p,measured,authors,t0,w,a,ref,indices,timing,width,
            readings(t,w,measured,ref),readings(t,w,authors,ref))


def compare(fit, trace):
    _,_,data,sim,_,_,_,_,ix,timing,_,obs,standard=controls()
    result=dict(voltage_nv=rms(trace-data),to_sim_nv=rms(trace-sim),
                weak=[fit[i] for i in [23,24,25]])
    for method in OPERATORS:
        model=np.array([r[method] for r in fit])
        residual=np.array([r[method] for r in obs])-model
        paper=np.array([r[method] for r in standard])-model
        full=timing-model[ix]
        result[method]=dict(rms=rms(residual),signed_ns=residual.tolist(),
                            simulation_rms=rms(paper),printed_rms=rms(full),
                            printed_minus_model_ns=full.tolist(),
                            median=float(np.median(abs(residual))),
                            peak_share=float(residual[24]**2/max(residual@residual,1.e-24)))
    return result


def setting(index):
    i=index%123
    if i<2:
        return jp.cal(i,0,0)["offset_db"]
    return (i-62)*.005


def packet(index):
    t,p,data,authors,t0,w,a,ref,ix,timing,width,obs,paper=controls()
    offset=setting(index)
    drive=np.sqrt(watts(a) if index<123 else 10**((-162.3-30)/10))*6.8363e8
    sigma=receiver.reference(2)[3]
    noisy_ref=receiver.rice(ref,sigma)
    def predict(dt,selected):
        u=np.arange(-7.,4.,dt)
        z=jp.integrate(m.RATES["2"],0.,0.,p[selected]+offset,drive,w,u)
        return a*np.array([[np.interp(t-t0,u,abs(v)) for v in group] for group in z])
    sensitive=[0,23,24,25,37]
    full=predict(.002,slice(None))
    fine=predict(.001,sensitive)
    err=float(np.max(abs(fine-full[:,sensitive])))
    if err>.0001:
        raise ValueError("insufficient resolution")
    scores={}
    for law,trace,refined in zip(jp.NAMES,full,fine):
        pairs={}
        for name,signal,base,control in [('clean',trace,ref,refined),
                ('rice',receiver.rice(trace,sigma),noisy_ref,receiver.rice(refined,sigma))]:
            rows=readings(t,w,signal,base)
            other=readings(t,w,control,base)
            check={k:max(abs(rows[i][k]-x[k]) for i,x in zip(sensitive,other)) for k in OPERATORS}
            pairs[name]=dict(compare(rows,signal),step_ns=check)
        scores[law]=pairs
    return dict(index=index,offset=offset,drive=drive,noise_nv=sigma,refinement_nv=err,scores=scores)


def combine(rows):
    if sorted(rows)!=list(range(246)):
        raise ValueError("missing probe or power")
    t,p,measured,authors,t0,w,a,ref,ix,timing,width,obs,standard=controls()
    trends={}
    for tag,base in [('reference',0),('printed',123)]:
        for law in jp.NAMES:
            for noise in ('clean','rice'):
                seq=[rows[base+k]['scores'][law][noise] for k in range(2,123)]
                card={}
                for method in OPERATORS:
                    z=np.array([s[method]['signed_ns'][24] for s in seq])
                    diffs=abs(np.diff(z))
                    j=int(np.argmax(diffs))
                    card[method]=dict(largest_adjacent_change_ns=float(diffs[j]),
                        offset_pair=[setting(j+2),setting(j+3)],row24_signed_ns=z.tolist(),
                        rms_ns=[s[method]['rms'] for s in seq],
                        max_step_ns=max(s['step_ns'][method] for s in seq))
                card.update(trace_rms_nv=[s['voltage_nv'] for s in seq],
                    competing=[s['weak'][1]['separation_ns'] for s in seq],
                    gap_nv=[s['weak'][1]['other_gap'] for s in seq])
                trends[tag+'/'+law+'/'+noise]=card
    return dict(controls={str(i):rows[i] for i in PRIMARY},measurements=obs,
                authors=compare(standard,authors),powers=p.tolist(),reported=timing.tolist(),
                reported_widths=width.tolist(),indices=ix.tolist(),trends=trends,
                grid_db=[setting(k) for k in range(2,123)],
                largest_waveform_step_nv=max(r['refinement_nv'] for r in rows.values()))


def main(block):
    if block=='test':
        from .test_pulse_branches import BranchTest
        if not unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromTestCase(BranchTest)).wasSuccessful():
            raise AssertionError('branch tests')
        evidence('preview',dict(witness=packet(124)))
    elif block=='score':
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents('signed-branches')
        result=combine({int(x['block']):f['result.json'] for x,f in packets})
        evidence('branches',dict(result,inputs=hashes))
    else:
        evidence('result',packet(int(block)))
    verdict('diagnostic')


if __name__=='__main__':
    main(sys.argv[1])
