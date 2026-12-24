"""Forward waveform transfer using the full measured and theoretical S7 maps."""
import sys
import unittest
import numpy as np
from scipy.optimize import curve_fit
from scipy.signal import fftconvolve
from rip_queue.science import evidence, verdict
from . import microwave as m, response, scan_input, budget, readout


def watts(peak_nv):
    # Peak waves on a 50 ohm line. The paper's 24.3 nV zero is -142.3 dBm.
    return (peak_nv*1e-9)**2/100.


def centres(t, y, width):
    # Same observational operators on model, measured and authors' simulations.
    def wave(t, a, mid, s):
        return a*np.exp(-.5*((t-mid)/s)**2)
    result = {}
    for option in ("gaussian", "no_floor"):
        def trial(t, a, mid, s, floor):
            return wave(t, a, mid, s)+floor
        args = ([max(y),0.,width],[0.,-2.,.15*width],[5*max(y),2.,3*width])
        if option=="gaussian":
            for row, v in zip(args,[0.,-max(y),max(y)]):
                row.append(v)
        use = slice(None,None,4)
        fit,_ = curve_fit(trial if option=="gaussian" else wave,t[use],y[use],
                          p0=args[0],bounds=args[1:],max_nfev=500)
        result[option] = float(1000*fit[1])
    result["energy"] = float(1000*np.sum(t*y**2)/np.sum(y**2))
    for scale in (.04,.12,.25):
        sigma = width*scale
        q = np.arange(-int(5*sigma/(t[1]-t[0])),int(5*sigma/(t[1]-t[0]))+1)*(t[1]-t[0])
        blurred = fftconvolve(y,np.exp(-.5*(q/sigma)**2), mode="same")
        result["smooth_"+str(scale)] = 1000*m.peak(t,blurred)
    return result


def compare(i):
    t,p,measured,author,_ = scan_input.maps()
    power = p[i]
    # Predefined bias correction derived from reflection magnitude, never timing.
    powers,_,_,timing,width = budget.sweep()
    j = int(np.argmin(abs(powers-power)))
    included = bool(abs(power-powers[j]) < .02)
    t0,w,a,b,_ = m.calibration(2)
    xref = a*np.exp(-.5*((t-t0)/w)**2)
    base = centres(t,xref,w)
    obs,sim = measured[i], author[i]
    result = dict(i=i, power=float(power), reported=float(timing[j]) if included else None,
                  error=float(width[j]) if included else None,
                  peak_nv=float(obs.max()), controls=dict(t0=t0,amplitude=a,width=w,offset=b),
                  observed={},predictions={})

    def add(key,signal,full_peak=None):
        shifts = {k:v-base[k] for k,v in centres(t,signal,w).items()}
        if full_peak is not None:
            shifts["exact_peak"] = full_peak
        values = dict(shift_ns=shifts, peak_nv=float(max(signal)))
        if key=="data":
            result["observed"]=values
        else:
            values.update(rms_nv=float(np.mean((obs-signal)**2)**.5),
                          authors_rms_nv=float(np.mean((sim-signal)**2)**.5),
                          residual_to_printed={k:float(timing[j]-v) for k,v in shifts.items()} if included else {})
            result["predictions"][key]=values
    add("data",obs)
    add("paper",sim)
    for code,setting in [("plotted",float(power)),("modulus",float(power+readout.OFFSET_DB))]:
        rates = m.tones(m.RATES["2"],setting)
        u,x,y,ref = m.field(rates,w,.001)
        for label,field in [("linear",abs(y)),("continuous",abs(ref))]:
            add(code+"_"+label,a*np.interp(t-t0,u,field),1000*m.peak(u,field))
        for mode,watts_in in [("printed",10**((-162.3-30)/10)),("reference",watts(a))]:
            drive = m.TAU*6.8363e14*np.sqrt(watts_in)*1.e-6
            z = abs(response.density(u,x,rates,drive))
            add(code+"_"+mode,a*np.interp(t-t0,u,z),1000*m.peak(u,z))
    result["data_minus_printed"] = {k:v-float(timing[j]) for k,v in result["observed"]["shift_ns"].items()} if included else {}
    if i in (23,24,25,37):
        result["sampled"] = dict(time_us=t[::10].tolist(),data_nv=obs[::10].tolist(),
             authors_nv=sim[::10].tolist(),finite_nv=(a*np.interp(t-t0,u,z))[::10].tolist())
    return result


def rms(values):
    return float(np.mean(np.square(values))**.5)


def combine(rows):
    if sorted(rows)!=list(range(41)):
        raise ValueError("incomplete map")
    all_rows = [rows[i] for i in range(41)]
    marked = [a for a in all_rows if a["reported"] is not None]
    if len(marked)!=26:
        raise ValueError("power-axis association")
    score = {}
    for key in ["data",*all_rows[0]["predictions"]]:
        def pick(row):
            return row["observed"] if key=="data" else row["predictions"][key]
        item = {}
        if key!="data":
            item["all_rms_nv"]=rms([pick(row)["rms_nv"] for row in all_rows])
            item["simulation_rms_nv"]=rms([pick(row)["authors_rms_nv"] for row in all_rows])
        for option in pick(marked[0])["shift_ns"]:
            r = [row["reported"]-pick(row)["shift_ns"][option] for row in marked]
            measured = [row["observed"]["shift_ns"].get(option) for row in all_rows]
            item[option] = dict(rms_ns=rms(r), median_abs_ns=float(np.median(np.abs(r))),
                                near_ns=[r[j] for j,row in enumerate(marked) if row["i"] in (24,25)],
                                count_sign=int(sum(row["reported"]*pick(row)["shift_ns"][option]>0 for row in marked)))
            if measured[0] is not None:
                item[option]["same_operator_rms_ns"]=rms(
                    [x-pick(row)["shift_ns"][option] for x,row in zip(measured,all_rows)])
        score[key]=item
    return dict(score=score,rows=all_rows)


def main(block):
    if block=="score":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("signed-voltage")
        payload=combine({int(a["block"]):r["trace.json"] for a,r in packets})
        evidence("joint",dict(payload,inputs=hashes))
    else:
        if block=="test":
            from .test_voltage import VoltageTest
            suite=unittest.defaultTestLoader.loadTestsFromTestCase(VoltageTest)
            if not unittest.TextTestRunner().run(suite).wasSuccessful():
                raise AssertionError("voltage or graph registration")
            block=24
        evidence("trace",compare(int(block)))
    verdict("diagnostic")


if __name__=="__main__":
    main(sys.argv[1])
