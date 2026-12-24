"""Calibrate on reflection amplitude, predict both delays and close the time moment."""
import sys
import unittest
import numpy as np
from scipy.optimize import minimize_scalar
from rip_queue.science import evidence, verdict
from . import microwave as m
from .figures import DATA


def account(rates,sigma,dt):
    # Real, on-resonance memory coordinates. Storing both endpoint amplitudes
    # independently lets us check the tick energy identity without a derivative.
    g,h,k,o=rates
    if 2*h<g or k<0:
        raise ValueError("active response")
    t,x,y,frequency=m.field(rates,sigma,dt)
    drift=np.array([[-h,-o/2],[o/2,-k]])
    solve=np.linalg.inv(np.eye(2)-dt*drift/2)
    (aa,ab),(ba,bb)=solve@(np.eye(2)+dt*drift/2)
    da,db=dt*np.sqrt(g)*solve[:,0]
    a,b=np.empty_like(x),np.empty_like(x)
    u,v=0.,0.
    for j,value in enumerate(x):
        u,v=aa*u+ab*v+da*value,ba*u+bb*v+db*value
        a[j],b[j]=u,v
    # a and b are endpoint amplitudes after the tick driven by x.
    am=.5*(a+np.r_[0,a[:-1]])
    bm=.5*(b+np.r_[0,b[:-1]])
    store=a*a+b*b
    refl=(x-np.sqrt(g)*am)**2
    loss1=(2*h-g)*am**2
    loss2=2*k*bm**2
    out=refl+loss1+loss2
    inp=x*x
    energy=inp.sum()
    time=lambda u: float(1000*np.sum(t*u)/u.sum()) if u.sum()>0 else None
    delay=float(1000*np.sum(t*(out-inp))/energy)
    # The first moment uses one measurement at the same tick for every output.
    # Both the integrated storage and incident energy include dt. It cancels.
    stored=float(1000*store.sum()/energy)
    return dict(reflected_peak_ns=m.peak(t,abs(y))*1000,
                spectral_reference_peak_ns=m.peak(t,abs(frequency))*1000,
                reflected_centroid_ns=time(refl),loss_centroid_ns=time(loss1+loss2),
                reflected_weight=float(refl.sum()/energy),
                storage_ns=stored,all_centroid_shift_ns=delay,closure_ns=delay-stored,
                min_store=float(min(store)),
                energy_error=float(out.sum()/energy-1),
                largest_tick_error=float(max(abs(dt*(inp-out)-np.diff(np.r_[0,store])))),
                response_error=float(max(abs(refl-abs(y)**2))))


def sweep():
    data=np.loadtxt(DATA/"power.txt",usecols=(0,1,2))
    x,y,width=data.T
    x=(x+width/2).reshape(3,-1)
    y=(y-width/2).reshape(3,-1)
    np.testing.assert_allclose(x,x[0]+np.zeros_like(x),atol=.01)
    powers=(x[0]-1178.249)/11.2-140
    modulus=(y[0]-383.311)/199.
    spectral,pulse=(y[1:]-482.811)*1000/199
    # Read full bar heights directly. One cap falls outside the frame.
    err=np.loadtxt(DATA/"power-errors.txt",usecols=(1,))
    if len(err)!=len(pulse):
        raise ValueError(f"{len(err)} widths, expected {len(pulse)}")
    return powers,modulus,spectral,pulse,-err*500/199


def sensitivity(omit):
    power,modulus,spectral,pulse,errors=sweep()
    # Entire scan or delete a single amplitude calibration point. Only the
    # control power offset can move. Both kinds of timing remain untouched.
    training=np.arange(len(power))!=omit
    def objective(offset):
        predicted=[abs(m.response(0,m.tones(m.RATES["2"],p,offset))) for p in power]
        return float(np.mean((np.array(predicted)[training]-modulus[training])**2))
    delta=float(minimize_scalar(objective,bounds=(-1,1),method="bounded").x)
    sigma=m.calibration(2)[1]
    result={}
    for label,offset in [("modulus_only",delta)]+([("no_adjustment",0.)] if omit<0 else []):
        values=[]
        for p in power:
            rate=m.tones(m.RATES["2"],p,offset)
            acc=account(rate,sigma,.001)
            delay=m.predict(rate,sigma,.001)["spectral_ns"]
            values.append(dict(acc,group_ns=delay,
                               magnitude=float(abs(m.response(0,rate)))))
        results=dict(rms_magnitude=float(np.sqrt(objective(offset))),offset_db=offset)
        for key,data in [("group_ns",spectral),("reflected_peak_ns",pulse),
                         ("reflected_centroid_ns",pulse)]:
            v=np.array([a[key] for a in values])
            residual=data-v
            results[key]=dict(rms_ns=float(np.sqrt(np.mean(residual**2))),
                              sign_matches=int(np.sum(v*data>0)),
                              residuals_ns=residual.tolist())
        results["min_storage_ns"]=float(min(v["storage_ns"] for v in values))
        results["max_closure_ns"]=float(max(abs(v["closure_ns"]) for v in values))
        results["max_tick_error"]=float(max(v["largest_tick_error"] for v in values))
        results["max_crosscheck"]=float(max(v["response_error"] for v in values))
        if omit<0:
            results["settings"]=values
        result[label]=results
    if omit<0:
        result["measured"]=dict(power_dbm=power.tolist(),magnitude=modulus.tolist(),
                                spectral_ns=spectral.tolist(),pulse_ns=pulse.tolist(),
                                plot_width_ns=errors.tolist())
        result["examples"]=[account(m.physical(i),m.calibration(i)[1],.00025) for i in range(4)]
    return result


def main(block):
    if block=="score":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("signed-budget")
        runs={int(a["block"]):body["storage.json"] for a,body in packets}
        if set(runs)!=set(range(27)):
            raise ValueError("missing calibration controls")
        c=[r["modulus_only"] for k,r in sorted(runs.items()) if k>0]
        evidence("joint",dict(inputs=hashes,nominal=runs[0],
            omitted_db=[v["offset_db"] for v in c],
            omitted_spectral_rms=[v["group_ns"]["rms_ns"] for v in c],
            omitted_peak_rms=[v["reflected_peak_ns"]["rms_ns"] for v in c],
            closure_ns=max(v["max_closure_ns"] for v in c)))
    else:
        from .test_budget import StorageTest
        suite=unittest.defaultTestLoader.loadTestsFromTestCase(StorageTest)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise AssertionError("storage audit")
        evidence("storage",sensitivity(int(block)-1))
    verdict("diagnostic")


if __name__=="__main__":
    main(sys.argv[1])
