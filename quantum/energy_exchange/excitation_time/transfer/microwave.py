"""Forward coherent exchange with one or two local memories. Microseconds internally."""
from functools import lru_cache
import csv
import numpy as np
from scipy.optimize import curve_fit
from scipy.signal import lfilter, find_peaks
from .figures import DATA

TAU = 2*np.pi
# Table S1. Rates before conversion from MHz. Γ10, γ10, γ20.
RATES = {"1a":(6.96,11.8,0.),"1b":(33.07,22.6,0.),"2":(2.316,1.176,2.364)}
ERRORS = {"1a":(.29,.8,0.),"1b":(.28,.4,0.),"2":(.018,.013,.042)}
# The matrix contains the shared apparatus parameters. Control-tone power varies.
SETTINGS = ("1b","1a","2","2")
COLOURS = (("green","red"),("purple","orange"),("green","red"),("green","orange"))


def response(freq, rates):
    g,h,k,o = rates
    q = h+1j*freq
    if o:
        q = q + .25*o**2/(k+1j*freq)
    return 1-g/q


def propagate(x, dt, rates, detune=0.):
    # Eliminate the midpoint memory from the forward difference equations.
    # D=2(1-z^-1)/dt and B=1+z^-1. Their ratio acts as a time derivative.
    g,h,k,o = rates
    b = np.array([1.,1.])
    diff = np.array([2./dt,-2./dt])+1j*detune*b
    den = diff+h*b
    if o:
        second = diff+k*b
        den = np.convolve(den,second)+.25*o*o*np.convolve(b,b)
        b = np.convolve(b,second)
    return lfilter(den-g*b,den,x)


def peak(t, a):
    j = np.argmax(a)
    if j<1 or j>=len(t)-1:
        raise ValueError("peak outside sampling interval")
    return float(t[j] + .5*(t[1]-t[0])*(a[j-1]-a[j+1])/(a[j-1]-2*a[j]+a[j+1]))


def field(rates, sigma, dt, detune=0.):
    t = np.arange(-int(np.ceil(9*sigma/dt)),int(np.ceil((9*sigma+4)/dt)))*dt
    x = np.exp(-.5*(t/sigma)**2)
    y = propagate(x,dt,rates,detune)
    ref = np.fft.ifft(np.fft.fft(x)*response(TAU*np.fft.fftfreq(len(t),dt)+detune,rates))
    return t,x,y,ref


def predict(rates, sigma, dt, detune=0., traces=None):
    t,x,y,ref = field(rates,sigma,dt,detune)
    a = abs(y)
    peaks = find_peaks(a,prominence=.01*max(a))[0]
    ratio = response(detune,rates)
    group = None if abs(ratio)<1e-10 else float(-1000*np.imag(
        (response(detune+.00001,rates)-response(detune-.00001,rates))/(.00002*ratio)))
    run = dict(forward=peak(t,a)*1000,reference=peak(t,abs(ref))*1000,
               spectral_ns=group, peak_amplitude=float(max(a)),
               energy_return=float((a@a)/(x@x)),
               max_field_disagreement=float(max(abs(y-ref))),
               lobes_ns=(t[peaks]*1000).tolist())
    if traces is not None:
        t0,width,amp,offset,observed = traces
        time,v = observed.T
        sampled = amp*np.interp(time-t0,t,a)
        forecast = amp*np.interp(time-t0,t,abs(ref))
        # Background offset is estimated on the reference alone.
        residual = v-offset-sampled
        ref_resid = v-offset-forecast
        grid = np.arange(0,len(v),max(1,len(v)//180))
        run.update(wave_rms_over_input=float(np.sqrt(np.mean(residual**2))/amp),
                   ref_rms_over_input=float(np.sqrt(np.mean(ref_resid**2))/amp),
                   trace_columns=["us","nV","predicted","obs_minus_predicted","obs_minus_standard"],
                   trace=np.column_stack((time,v,sampled+offset,residual,ref_resid))[grid].tolist())
    return run


def tones(mhz, power=None, shift=0.):
    # Table S1 and supplement S6. k21 = sqrt(2)*k10, Ω in radians per second.
    omega = 0 if power is None else np.sqrt(2)*6.8363e14*10**((power+shift-30)/20)*1.e-6
    return (*[float(TAU*v) for v in mhz],float(TAU*omega))


def vertices(name):
    curves = {}
    for line in (DATA/name).read_text().splitlines():
        toks = line.split()
        if toks[-1]=="RG":
            rgb = tuple(map(float,toks[:3]))
            key = "green" if rgb[0]==0 else ("purple" if rgb[2]>.5 else
                                           ("red" if rgb[1]==0 else "orange"))
            paths = curves.setdefault(key,[])
        elif toks[-1]=="cm":
            pos = np.array(toks[-3:-1],dtype=float)
            paths.append(pos)
        elif toks[-1]=="l":
            paths.append(pos+np.array(toks[:2],dtype=float))
    return {k:np.array(v) for k,v in curves.items()}


def second_cooldown():
    # Fig S3c hollow triangles. Vertical positions are vertices, not centres.
    series = vertices("second.txt")
    values = {}
    for key,ghz in (("1a",7.6057),("1b",7.799)):
        vals = []
        for color in ("red","orange","green"):
            x,y = series[color].T
            freq = 7.60+.25*(x-992.3691)/(1306.9991-992.3691)
            near = np.argmin(abs(freq-ghz))
            if abs(freq[near]-ghz)>.0005:
                raise ValueError("triangle selection")
            vals.append(float((y[near]-3.8-94.5542)*30/(256.9342-94.5542)))
        values[key]=vals
    return values


@lru_cache(None)
def measurements():
    with (DATA.parent.parent/"cheng-delay-candidates.csv").open() as f:
        return list(csv.DictReader(f))


@lru_cache(None)
def calibration(index):
    row=measurements()[index]
    curves=vertices("device"+row["device"]+".txt")
    def convert(points):
        x,y=points.T
        if row["device"]=="1":
            return np.column_stack(((x-1209.8574)*1.2/(1352.6074-1067.1074),
                                    (y-84.2098)*10/(284.0898-84.2098)))
        return np.column_stack(((x-1182.6729)*5/(1353.6729-1068.5428),
                                (y-79.3042)*2/(264.1842-79.3042)))
    source,sig = COLOURS[index]
    if source!=row["reference_colour"] or sig!=row["pulse_colour"]:
        raise ValueError("reference mismatch")
    t,v=convert(curves[source]).T
    def gaussian(t,t0,width,amp,offset):
        return amp*np.exp(-.5*((t-t0)/width)**2)+offset
    pars,_=curve_fit(gaussian,t,v,p0=[0.,.21 if index<2 else 1.,max(v),0.])
    return (*map(float,pars), convert(curves[sig]))


def physical(index, alternate=False):
    key = SETTINGS[index]
    values = RATES[key]
    if index<2 and alternate:
        values = (*second_cooldown()[key][:2],0.)
    power = None if index<2 else float(measurements()[index]["setting"])
    return tones(values,power)


def nominal():
    result = {}
    for i, row in enumerate(measurements()):
        fit = calibration(i)
        obs,err=float(row["delay_ns"]),float(row["printed_plus_minus_ns"])
        profiles={}
        for second in ([False,True] if i<2 else [False]):
            rates=physical(i,second)
            run=predict(rates,fit[1],.00025,traces=fit)
            run.update(residual=obs-run["forward"],printed_widths=(obs-run["forward"])/err,
                       reference_residual=obs-run["reference"],
                       coarse_ns=predict(rates,fit[1],.001)["forward"])
            profiles["triangles" if second else "table"]=run
        result[i]=dict(source=row,input_fit=list(fit[:4]),profiles=profiles)
    controls={}
    for width,delta,printed in [(.105,0,159),(.728,0,269),(1.04,0,273),(1.,-5,15),
                                (1.,-1,161),(1.,0,271)]:
        run=predict(tones(RATES["2"]),width,.00025,TAU*delta)
        controls[f"{width}_{delta}"]=dict(run,printed_ns=printed)
    for power in [-152.1,-139.4,-138.1,-136.,-115.1]:
        controls[str(power)] = predict(tones(RATES["2"],power),calibration(2)[1],.00025)
    return dict(observations=result,controls=controls,second_mhz=second_cooldown())


def main():
    from rip_queue.science import evidence, verdict
    from .test_transfer import MicrowaveTest
    import unittest
    test = unittest.defaultTestLoader.loadTestsFromTestCase(MicrowaveTest)
    if not unittest.TextTestRunner(verbosity=2).run(test).wasSuccessful():
        raise AssertionError("microwave")
    evidence("pulses",nominal())
    verdict("diagnostic")


if __name__=="__main__":
    main()
