"""Spectroscopy-only calibration, then a common time-domain test at 41 powers."""
import sys
import unittest
import numpy as np
from scipy.optimize import least_squares
from rip_queue.science import verdict, evidence
from . import microwave as m, scan_input, budget, receiver
from .voltage import watts,rms,centres

NAMES=("linear","weak_coherences","population")
SUBSETS=("modulus","joint","omit_orange","omit_cyan","omit_red")


def integrate(rates,probe_offset,control_offset,powers,drive,width,t):
    """Solve the three versions in parallel. Frequencies supplied in MHz.

    a, b and c correspond to rho10/i, rho20, rho21/i, scaled by half
    the incident peak Rabi frequency. P and Q are the excited populations.
    """
    g,h,k=m.TAU*np.asarray(rates)
    probe,control=m.TAU*probe_offset,m.TAU*control_offset
    o=m.TAU*np.sqrt(2)*6.8363e14*10**((powers-30)/20)*1.e-6
    half=m.TAU*drive/2.
    H=h+1j*probe
    K=k+1j*(probe+control)
    J=h+k+1j*control
    # In the middle branch set rho00=1, use the three printed coherence
    # equations, and keep gamma21=h+k as an explicit independent assumption.
    finite=np.array([[0.],[1.],[1.]])
    coupled=np.array([[0.],[0.],[1.]])
    def step(state,x):
        a,b,c,P,Q=state
        p=x*half*finite
        return np.array([-H*a+x*(1-2*P-Q)+.5*o*b,
                         -K*b-.5*o*a+p*c,
                         -J*c-p*b+o*(P-Q)/(2*half),
                         coupled*(2*half*p*a.real-o*half*c.real)+2*g*Q-g*P,
                         coupled*o*half*c.real-2*g*Q])
    state=np.zeros((5,3,len(powers)),complex)
    out=np.empty((3,len(powers),len(t)),complex)
    dt=t[1]-t[0]
    x=np.exp(-.5*(t/width)**2)
    mid=np.exp(-.5*((t+dt/2)/width)**2)
    out[:,:,0]=x[0]
    for j in range(len(t)-1):
        a=step(state,x[j])
        b=step(state+dt/2*a,mid[j])
        c=step(state+dt/2*b,mid[j])
        d=step(state+dt*c,x[j+1])
        state+=dt/6*(a+2*b+2*c+d)
        out[:,:,j+1]=x[j+1]-g*state[0]
    if not np.isfinite(out).all():
        raise ValueError("unstable")
    return out


def cal(subset,band,detuning):
    # Frozen table or hard parameter boxes. Both printed loss constraints
    # are audited separately. No inferred timing or spectral derivative is fit.
    powers,r,slopes,_,_=budget.sweep()
    rows=receiver.check_phase()
    phase=np.array([row["phase_residual_deg"] for row in rows])
    f=np.array([row["detuning_mhz"] for row in rows])
    u=np.array([row["power"] for row in rows])[:,None]
    nominal=np.array(m.RATES["2"])
    widths=np.array(m.ERRORS["2"])
    def unpack(x):
        return nominal+band*widths*x[:3], x[3]*.5, x[4]*.013*max(1,band) if detuning else 0., x[5]*.25 if detuning==2 else 0.
    def spectrum(x,p,delta):
        (g,h,k),shift,dp,dc=unpack(x)
        om=np.sqrt(2)*6.8363e14*10**((p+shift-30)/20)*1.e-6
        return 1-g/(h+1j*(delta+dp)+.25*om**2/(k+1j*(delta+dp+dc)))
    zero=np.zeros(6)
    observed=spectrum(zero,u,f)*np.exp(1j*np.deg2rad(phase))
    def residual(x):
        mag=r-abs(spectrum(x,powers,0.))
        angle=np.angle(observed/spectrum(x,u,f))
        return mag,angle
    use=np.array([[False]*3,[True]*3,[False,True,True],[True,False,True],[True,True,False]][subset])
    def objective(x):
        mag,angle=residual(x)
        # One mean square per observable in dimensionless field units.
        # Uniform angular weighting in radians. A choice, not a noise likelihood.
        items=[mag/np.sqrt(mag.size)]
        if use.any():
            items.append(angle[use].ravel()/np.sqrt(angle[use].size))
        return np.concatenate(items)
    def feasible(x):
        (g,h,k),_,_,_=unpack(x)
        return bool(h>=g/2 and k>=g and abs(h-g/2-.017)<=.016*max(1,band)
                    and abs(k-g-.048)<=.046*max(1,band))
    # A small deterministic set of starts brackets the reflection minimum.
    # Fix detunings when fitting magnitudes alone to avoid unidentifiable shifts.
    trials=[]
    for seed in (-.6,.0,.6):
        x0=np.zeros(6)
        x0[3]=seed
        v=least_squares(objective,x0,bounds=(-1,1),max_nfev=500)
        if v.success:
            trials.append(v)
    fit=min(trials,key=lambda v:v.cost)
    x=fit.x
    rates,offset,dp,dc=unpack(x)
    mag,angle=residual(x)
    eps=.00001
    grad=(spectrum(x,powers,eps)-spectrum(x,powers,-eps))/(2*eps)
    group=-1000*np.imag(grad/spectrum(x,powers,0.))/m.TAU
    return dict(subset=SUBSETS[subset],band=band,detuning=detuning,
                rates=rates.tolist(),offset_db=float(offset),probe_mhz=float(dp),control_mhz=float(dc),
                loss_constraints=feasible(x),mag_rms=rms(mag),mag_residual=mag.tolist(),
                phase_rms_deg=[rms(np.rad2deg(a)) for a in angle],
                phase_residual_deg=np.rad2deg(angle).tolist(),
                spectral_residual_ns=(slopes-group).tolist(),spectral_rms_ns=rms(slopes-group))


def packet(block):
    # 13 calibration choices × three rate budgets × two probe levels.
    which=block%13
    sub,det=(0,0) if not which else (1+(which-1)%4,(which-1)//4)
    cfg=cal(sub,block//13%3,det)
    t,p,measured,authors,_=scan_input.maps()
    t0,w,a,b,_=m.calibration(2)
    power=watts(a) if block<39 else 10**((-162.3-30)/10)
    drive=np.sqrt(power)*6.8363e14*1.e-6
    cfg.update(probe_calibration="reference" if block<39 else "printed",drive_mhz=float(drive))
    def predict(dt,selected):
        u=np.arange(-7.,4.,dt)
        fields=integrate(cfg["rates"],cfg["probe_mhz"],cfg["control_mhz"],
                         p[selected]+cfg["offset_db"],drive,w,u)
        return a*np.array([[np.interp(t-t0,u,abs(v)) for v in group] for group in fields])
    sensitive=[0,24,25,37]
    for dt in (.004,.002,.001,.0005):
        full=predict(dt,slice(None))
        fine=predict(dt/2,sensitive)
        worst=float(np.max(abs(full[:,sensitive]-fine)))
        if worst<=.00005:
            break
    cfg["step_us"]=dt
    if worst>.0001:
        raise ValueError(f"refinement discrepancy {worst} nV")
    # Read every waveform with exactly the same operator as signed-voltage.
    reference=a*np.exp(-.5*((t-t0)/w)**2)
    base=centres(t,reference,w)["gaussian"]
    def read(wave):
        return np.array([centres(t,v,w)["gaussian"]-base for v in wave])
    y=read(measured)
    standard=read(authors)
    powers,_,_,timing,_=budget.sweep()
    indices=[int(np.argmin(abs(p-power))) for power in powers]
    np.testing.assert_allclose(p[indices],powers,atol=.02)
    result={}
    for name,q,qfine in zip(NAMES,full,fine):
        tau=read(q)
        residual=y-tau
        result[name]=dict(measured_minus_model_ns=residual.tolist(),
                    published_minus_model_ns=(timing-tau[indices]).tolist(),
                    pulse_rms_ns=rms(timing-tau[indices]),timing_rms_ns=rms(residual),
                    timing_median_ns=float(np.median(abs(residual))),
                    trace_rms_nv=rms(measured-q),simulation_rms_nv=rms(authors-q),
                    author_timing_rms_ns=rms(standard-tau),
                    near_ns=residual[[24,25]].tolist(),
                    step_difference_ns=float(max(abs(tau[sensitive]-read(qfine)))))
    return dict(block=block,config=cfg,refinement_nv=worst,score=result,
                measured_ns=y.tolist(),authors_ns=standard.tolist(),power_dbm=p.tolist())


def combine(data):
    if sorted(data)!=list(range(78)):
        raise ValueError("incomplete joint fits")
    rows=[data[k] for k in sorted(data)]
    by_law={}
    for mode in ("reference","printed"):
        for law in NAMES:
            group=[row for row in rows if row["config"]["probe_calibration"]==mode
                   and row["config"]["loss_constraints"]]
            # Primary fit fixed before any output timing. Report ranges, never
            # select a calibration on the held timing values.
            primary=next(x for x in group if x["block"]%39==1)
            by_law[mode+"/"+law]=dict(primary=primary["score"][law],primary_id=primary["block"],
                        eligible=len(group),ranges={name:[float(min(v)),float(max(v))]
                            for name in ("pulse_rms_ns","timing_rms_ns","timing_median_ns",
                                         "trace_rms_nv","simulation_rms_nv","step_difference_ns")
                            for v in [[q["score"][law][name] for q in group]]})
    return dict(comparisons=by_law,measurements={key:rows[0][key]
                for key in ("measured_ns","authors_ns","power_dbm")},
                cases=[{k:v for k,v in row.items() if k not in ("measured_ns","authors_ns","power_dbm")}
                       for row in rows])


def main(block):
    if block=="score":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("signed-joint-pulse")
        evidence("joint",dict(combine({int(a["block"]):r["result.json"] for a,r in packets}),inputs=hashes))
    elif block=="test":
        from .test_joint_pulse import JointPulseTest
        suite=unittest.defaultTestLoader.loadTestsFromTestCase(JointPulseTest)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise AssertionError("joint drive controls")
        evidence("preview",dict(primary=packet(1),boundary=packet(77)))
    else:
        evidence("result",packet(int(block)))
    verdict("diagnostic")


if __name__=="__main__":
    main(sys.argv[1])
