"""What can a calibrated noisy magnitude receiver explain about the reported shifts?"""
import sys
import unittest
import numpy as np
from scipy.optimize import least_squares
from scipy.special import i0e, i1e
from scipy.signal import fftconvolve
from rip_queue.science import evidence, verdict
from . import microwave as m, scan_input as graph, cooldown, response, readout, budget
from .voltage import watts, rms, centres


def rice(v,sigma):
    # Mean of |v + nI + i nQ| for equal independent Gaussian quadratures.
    u=(v/sigma)**2/4
    return sigma*np.sqrt(np.pi/2)*((1+2*u)*i0e(u)+2*u*i1e(u))


def check_phase():
    x,y=(a.reshape(2,3,44) for a in graph.markers(graph.ROOT/"pump-phase-slope.txt"))
    f=(x-750.0312)*20/299
    deg=(y[1]-542.8784)*450/199
    slope=(y[0]-184.5)*600/199
    rows=[]
    for j,p in enumerate((-138.1,-127.1,-152.1)):
        rates=m.tones(m.RATES["2"],p)
        z=f[1,j]*m.TAU
        r=m.response(z,rates)
        e=.00001
        group=-1000*np.imag((m.response(z+e,rates)-m.response(z-e,rates))/(2*e*r))
        phase=np.angle(np.exp(1j*np.deg2rad(deg[j]))/r,deg=True)
        rows.append(dict(power=p,grid_gap_mhz=float(max(abs(f[1,j]-f[0,j]))),
                         detuning_mhz=f[1,j].tolist(),phase_residual_deg=phase.tolist(),
                         phase_rms_deg=rms(phase),slope_residual_ns=(slope[j]-group).tolist(),
                         slope_rms_ns=rms(slope[j]-group)))
    return rows


def estimate(t,y,width):
    # Finite detector time window. Preserve both smoothed maxima and energy means.
    energy=y*y
    k=int(5*.12*width/(t[1]-t[0]))
    kernel=np.exp(-.5*(np.arange(-k,k+1)*(t[1]-t[0])/(.12*width))**2)
    blurred=fftconvolve(y,kernel[None,:],mode="same",axes=1)
    j=blurred.argmax(axis=1)
    return dict(peak=1000*t[j],energy=1000*(energy@t)/np.sum(energy,axis=1))


def reference(i):
    # Sample the original plotted reference, retaining its own correlations.
    j=min(i,2)
    t0,w,a,b,_=m.calibration(j)
    x,y=m.vertices("device"+("1" if j<2 else "2")+".txt")[m.COLOURS[j][0]].T
    if j<2:
        t=(x-1209.8574)*1.2/(1352.6074-1067.1074)
        v=(y-84.2098)*10/199.88
    else:
        t=(x-1182.6729)*5/(1353.6729-1068.5428)
        v=(y-79.3042)*2/184.88
    # Uniform samples for spectra. Use the high-signal portion for the noise scale.
    grid=np.linspace(t.min(),t.max(),len(t))
    voltage=np.interp(grid,t,v)
    def gaussian(par):
        return par[2]*np.exp(-.5*((grid-par[0])/par[1])**2)
    strong=abs(grid-t0)<1.5*w
    pars=np.array([t0,w,a])
    for _ in range(3):
        diff=voltage-gaussian(pars)
        sigma=float(diff[strong].std())
        pars=least_squares(lambda par: rice(gaussian(par),sigma)-voltage,pars,
                           bounds=([-w,w/2,a/2],[w,2*w,2*a])).x
    diff=voltage-rice(gaussian(pars),sigma)
    return grid,voltage,pars,sigma,diff


def sample(i):
    grid,ref,(t0,w,a),noise,resid=reference(i)
    p=None
    reported=None
    if i<2:
        _,_,_,_,obs=m.calibration(i)
        t=np.linspace(grid.min(),grid.max(),len(grid))
        data=np.interp(t,*obs.T)
        g,h,_,_=m.physical(i)
        u,x,linear,_=m.field(m.physical(i),w,.0005)
        rates=np.array([[g,h,0.,m.TAU*cooldown.probe_mhz(a,i),g]])
        finite=cooldown.evolve(rates,u,x)[0][0]
        black=response.printed_curves(1)
        sim=np.interp(t,*black[2+i])
        reported=float(m.measurements()[i]["delay_ns"])
    else:
        j=i-2
        t,powers,measured,authors,_=graph.maps()
        p=float(powers[j])
        data,sim=measured[j],authors[j]
        settings,_,_,timing,_=budget.sweep()
        pos=int(np.argmin(abs(settings-p)))
        if abs(settings[pos]-p)<.02:
            reported=float(timing[pos])
        rates=m.tones(m.RATES["2"],p+readout.OFFSET_DB)
        u,x,linear,_=m.field(rates,w,.001)
        finite=response.density(u,x,rates,m.TAU*6.8363e14*np.sqrt(watts(a))*1.e-6)
    incident=a*np.exp(-.5*((t-t0)/w)**2)
    fields=dict(linear=a*np.interp(t-t0,u,abs(linear)),
                finite=a*np.interp(t-t0,u,abs(finite)),paper=sim)
    ref=np.interp(t,grid,ref)
    resid=np.interp(t,grid,resid)
    return t,ref,incident,data,fields,w,noise,resid,p,reported


def draw(i,mode):
    t,ref,incident,data,fields,w,noise,resid,p,reported=sample(i)
    # Sensitivity to time correlation with equal point variance. The residual
    # spectrum includes possible reference imperfections. Never infer it from output.
    amp=abs(np.fft.rfft(resid-resid.mean()))
    if mode=="white":
        amp[:]=1.
    amp/=np.sqrt((amp[0]**2+2*np.sum(amp[1:]**2)-(amp[-1]**2 if len(t)%2==0 else 0))/len(t))
    rng=np.random.default_rng(35311+i)
    def noise_draw():
        z=rng.standard_normal((32,len(t)))
        return noise*np.fft.irfft(np.fft.rfft(z)*amp,n=len(t))

    observations=centres(t,data,w)
    control=centres(t,ref,w)
    measured={k:v-control[k] for k,v in observations.items()}
    predictions={}
    trials={key:dict(peak=[],energy=[]) for key in fields}
    for block in range(16):
        # The same reference draw and output noise are used across alternatives.
        # Across powers these are marginal sensitivities, with no joint probability.
        zero=estimate(t,np.hypot(incident+noise_draw(),noise_draw()),w)
        real,imag=noise_draw(),noise_draw()
        for key,v in fields.items():
            value=estimate(t,np.hypot(v+real,imag),w)
            for op in value:
                trials[key][op].extend((value[op]-zero[op]).tolist())
    for key,v in fields.items():
        expectation=rice(v,noise)
        clean=centres(t,v,w)
        noisy=centres(t,expectation,w)
        base=centres(t,rice(incident,noise),w)
        raw_base=centres(t,incident,w)
        out=dict(clean_rms_nv=rms(v-data),mean_rms_nv=rms(expectation-data),
                 clean={k:x-raw_base[k] for k,x in clean.items()},
                 mean={k:x-base[k] for k,x in noisy.items()})
        for op,values in trials[key].items():
            low,mid,high=np.percentile(values,[5,50,95])
            target=measured["smooth_0.12" if op=="peak" else "energy"]
            out[op]=dict(interval_ns=[float(low),float(mid),float(high)],
                         observation_ns=target,inside=bool(low<=target<=high))
        predictions[key]=out
    return dict(i=i,noise=mode,noise_nv=noise,power=p,reported_ns=reported,
                reference_peak_nv=float(max(incident)),sigma_us=w,observed=measured,
                predictions=predictions)


def combine(rows):
    if sorted(rows)!=list(range(86)):
        raise ValueError("incomplete noise controls")
    scores={}
    for offset in (0,43):
        controls=[rows[i+offset] for i in range(2,43)]
        marked=[r for r in controls if r["reported_ns"] is not None]
        if len(marked)!=26:
            raise ValueError("incorrect timing subset")
        modes={}
        for law in ("linear","finite","paper"):
            def prediction(r):
                return r["predictions"][law]
            item={name:rms([prediction(r)[name] for r in controls])
                  for name in ("clean_rms_nv","mean_rms_nv")}
            for op in ("peak","energy"):
                item[op+"_inside"]=sum(prediction(r)[op]["inside"] for r in controls)
            for form in ("mean","clean"):
                item[form]={k:dict(
                    same_rule_rms_ns=rms([r["observed"][k]-prediction(r)[form][k] for r in controls]),
                    reported_rms_ns=rms([r["reported_ns"]-prediction(r)[form][k] for r in marked]))
                    for k in marked[0]["observed"]}
            modes[law]=item
        scores[controls[0]["noise"]]=modes
    return dict(scores=scores,rows=[rows[j] for j in sorted(rows)],spectrum=check_phase())


def main(block):
    if block=="score":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("signed-receiver")
        payload=combine({int(a["block"]):r["result.json"] for a,r in packets})
        evidence("joint",dict(payload,inputs=hashes))
    elif block=="test":
        from .test_receiver import ReceiverTest
        suite=unittest.defaultTestLoader.loadTestsFromTestCase(ReceiverTest)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise AssertionError("receiver checks")
        evidence("preview",dict(spectrum=check_phase(),example=draw(26,"spectrum"),first=draw(0,"white")))
    else:
        i=int(block)
        evidence("result",draw(i%43,("white","spectrum")[i//43]))
    verdict("diagnostic")


if __name__=="__main__":
    main(sys.argv[1])
