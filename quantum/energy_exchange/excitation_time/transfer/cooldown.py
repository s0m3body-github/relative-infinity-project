"""Two cooldowns, two-level population dynamics, and the 13 withheld bias points."""
import sys
import unittest
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import qmc
from rip_queue.science import evidence, verdict
from . import microwave as m, scan_input
from .voltage import watts, rms


def evolve(samples,t,x,history=False):
    """Implicit midpoint. a is coherence normalised to incident field, P is population."""
    g,h,d,o,r = samples.T
    dt = t[1]-t[0]
    root = np.sqrt(g)
    B = 2./dt
    inv = 1/(B+h+1j*d)
    link = o**2/(2*root)
    a = np.zeros_like(inv)
    p = np.zeros_like(g)
    wave = np.empty((len(g),len(t)),complex)
    record = np.empty(wave.shape) if history else None
    for j,u in enumerate(x):
        # Solve the two midpoint equations by eliminating the coherence.
        driven = inv*(B*a+root*u)
        pop = (B*p+link*u*driven.real)/(B+r+o**2*u*u*inv.real)
        avg = driven-2*inv*root*u*pop
        wave[:,j] = u-root*avg
        a,p = 2*avg-a,2*pop-p
        if history:
            record[:,j] = p
    return wave,record


def probe_mhz(a,i):
    return np.sqrt(watts(a))*(2.0185e15 if i==0 else 9.37e14)*1.e-6


def packet(index):
    i=index%2
    key=m.SETTINGS[i]
    g0,h0,_=m.RATES[key]
    sg,sh,_=m.ERRORS[key]
    df=(.4,.7)[i]
    c0,sc=((6.1,.4),(8.3,.8))[i]
    t0,w,a,b,obs=m.calibration(i)
    drive=probe_mhz(a,i)
    if not 0 < drive < 3.:
        raise ValueError("unexpected drive in MHz")
    # Nested size, same 4096 Sobol directions at the two scales. Rates in MHz.
    band=1+index//32
    section=index//2%16
    u=qmc.Sobol(4,seed=39348+i).random_base2(12).reshape(16,256,4)[section]
    g,h,d=(np.array([g0,h0,0.])+(2*u[:,:3]-1)*band*[sg,sh,df]).T
    r=g+(2*h-g)*u[:,3]
    accepted=(h>=g/2)&(abs(h-g/2-c0)<=sc*band)
    rates=np.array([g,h,d,np.full_like(g,drive),r]).T[accepted]
    rates=np.vstack(([[g0,h0,0,drive,g0],[g0,h0,0,0,g0]],rates))
    def run(dt,samples):
        t=np.arange(-int(8*w/dt),int(8*w/dt))*dt
        x=np.exp(-.5*(t/w)**2)
        field,_=evolve(samples*m.TAU,t,x)
        v=np.abs(field)
        times=np.array([m.peak(t,row)*1000 for row in v])
        # Do not change any gain, additive baseline, pulse width or alignment.
        errors=[rms((obs[:,1]-b)/a-np.interp(obs[:,0]-t0,t,row)) for row in v]
        return np.column_stack((times,v.max(axis=1),errors))
    main=run(.001,rates)
    # Step halving on the nominal controls and both timing extrema of every block.
    idx=[0,1,int(main[:,0].argmin()),int(main[:,0].argmax())]
    fine=run(.0005,rates[idx])
    return dict(i=i,band=band,section=section,controls=main[:2].tolist(),
                rabi_mhz=float(drive),max_step_diff_ns=float(max(abs(fine[:,0]-main[idx,0]))),
                columns=["g","h","detuning","drive","relaxation","peak_ns","peak_fraction","wave_rms"],
                rows=np.column_stack((rates,main))[2:].tolist())


def phase_model(f,pars):
    g,h,shift,phase,slope=pars
    return (1-g/(h+1j*(f-shift)))*np.exp(1j*(phase+slope*f))


def wings(index):
    # First cooldown only. The measured slope is derived from the phase.
    i=index%2
    cut=[3,6,12,20,30,50][index//2%6]
    background=index//12
    x,phi,delay=scan_input.spectra()
    f,y,z=x[0,i],np.deg2rad(phi[i]),delay[i]
    train=abs(f)>=cut
    def unpack(v):
        # h = g/2 + loss. Nonnegative coherent dissipation.
        g,loss,df=v[:3]
        return [g,g/2+loss,df,v[3] if background else 0.,v[4] if background==2 else 0.]
    def residual(v):
        return np.angle(phase_model(f,unpack(v))*np.exp(-1j*y))
    size=3+background
    seed=([7.,8.,0.,0.,0.] if i==0 else [30.,5.,0.,0.,0.])[:size]
    sol=least_squares(lambda v:residual(v)[train],seed,
                      bounds=([.01,.01,-5.,-.6,-.005][:size],[70.,40.,5.,.6,.005][:size]),
                      loss="soft_l1",f_scale=.025)
    if not sol.success:
        raise ArithmeticError("phase fit")
    params=unpack(sol.x)
    def group(x):
        eps=.00001
        r=phase_model(x,params)
        return -1000*np.imag((phase_model(x+eps,params)-phase_model(x-eps,params))/(2*eps*r))/m.TAU
    ph=np.rad2deg(residual(sol.x))
    signed=z-group(x[1,i])
    return dict(i=i,cut=cut,background=background,params=params,
                wing_deg=rms(ph[train]),held_deg=rms(ph[~train]),held_ns=rms(signed[~train]),
                central_slope_ns=float(group(0.)),background_ns=float(-1000*params[-1]/m.TAU),
                phase_residual_deg=(-ph).tolist(),slope_residual_ns=signed.tolist())


def bias_control():
    f,y,mod,sets=scan_input.bias()
    controls=[]
    for epoch,(freq,target) in enumerate(((f[:23],y[:23]),(f[23:],y[23:]))):
        lines=sets[epoch]
        np.testing.assert_allclose(lines[0,0],lines[1,0],atol=.2)
        np.testing.assert_allclose(lines[0,0],lines[2,0],atol=.2)
        nodes=lines[0,0]
        rows=[]
        for j,(freq_i,obs) in enumerate(zip(freq,target)):
            near=int(np.argmin(abs(nodes-freq_i)))
            order=np.argsort(nodes,kind="stable")
            at=np.array([np.interp(freq_i,nodes[order],v[order]) for v in lines[:,1]])
            res={}
            for kind,(g,h,loss) in [("nearest",lines[:,1,near]),("interpolated",at)]:
                if h<=0 or g<=0:
                    raise ValueError("nonpositive rate")
                rate=m.tones([g,h,0.])
                ratio=abs(m.response(0.,rate))
                group=None if ratio<1e-8 else float(1000*g/(m.TAU*h*(g-h)))
                predictions=[]
                if epoch:
                    # Use both observed width controls at all bias settings.
                    for k in (0,1):
                        sigma=m.calibration(k)[1]
                        a=m.predict(rate,sigma,.0005)
                        predictions.append(dict(peak=a["forward"],reference=a["reference"],
                            residual=obs-a["forward"],lobes=a["lobes_ns"]))
                res[kind]=dict(g=g,h=h,loss=loss,loss_gap=h-g/2-loss,modulus=ratio,group_ns=group,
                               group_residual=None if group is None else obs-group,
                               pulses=predictions)
            rows.append(dict(f_mhz=freq_i,obs_ns=obs,modulus=mod[j] if epoch==0 else None,
                             nearest_mhz=nodes[near],delta_mhz=freq_i-nodes[near],models=res))
        controls.append(rows)
    return controls


def reduce_runs(data):
    if sorted(data)!=list(range(101)):
        raise ValueError("incomplete cooldown study")
    scans=[]
    for i in [0,1]:
        for band in [1,2]:
            blocks=[v for j,v in sorted(data.items()) if j<64 and v["band"]==band and v["i"]==i]
            if [b["section"] for b in blocks]!=list(range(16)):
                raise ValueError("missing rate blocks")
            rows=np.array([row for b in blocks for row in b["rows"]])
            line=m.measurements()[i]
            residual=float(line["delay_ns"])-rows[:,5]
            half=float(line["printed_plus_minus_ns"])
            scans.append(dict(i=i,band=band,accepted=len(rows),columns=blocks[0]["columns"],
                  controls=blocks[0]["controls"],rabi_mhz=blocks[0]["rabi_mhz"],
                  max_step_ns=max(b["max_step_diff_ns"] for b in blocks),
                  span_ns=[float(min(rows[:,5])),float(max(rows[:,5]))],
                  within_1=int(np.sum(abs(residual)<=half)),within_2=int(np.sum(abs(residual)<=2*half)),
                  closest=rows[np.argmin(abs(residual))].tolist(),
                  best_envelope=rows[np.argmin(rows[:,7])].tolist()))
    return dict(scans=scans,wing_fits=[data[k] for k in range(64,100)],bias=data[100])


def main(block):
    if block=="score":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("signed-cooldown")
        payload=reduce_runs({int(a["block"]):r["result.json"] for a,r in packets})
        evidence("joint",dict(payload,inputs=hashes))
    elif block=="test":
        from .test_cooldown import CooldownTest
        suite=unittest.defaultTestLoader.loadTestsFromTestCase(CooldownTest)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise AssertionError("cooldown controls")
        evidence("preview",dict(trial=packet(0),phase=wings(1),bias=bias_control()))
    else:
        k=int(block)
        result=packet(k) if k<64 else wings(k-64) if k<100 else bias_control()
        evidence("result",result)
    verdict("diagnostic")


if __name__=="__main__":
    main(sys.argv[1])
