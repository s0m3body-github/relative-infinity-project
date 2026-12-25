"""One physical analogue, ordinary nonlinear propagation and a restricted intensity readout."""
import sys
import math
import numpy as np
from rip_queue.science import evidence, verdict
from . import optic_check,recovery

# (nonlinearity, dB/km, beta2, impulse width, bias, power contrast scale)
SETTINGS = {"nominal":(10.,1.,1.,15.,0.,1.), "linear":(0.,1.,1.,15.,0.,1.),
            "bias":(10.,1.,1.,15.,.10,1.), "slow":(10.,1.,1.,100.,0.,1.),
            "low":(9.5,1.5,1.,15.,0.,.95), "high":(10.5,.5,1.,15.,0.,1.05),
            "reference":(0.,1.,1.,15.,math.pi/2,1.)}
POWERS = {"even":0.,"weak":.04,"strong":.60,"reserved":.30}
GRIDS = {"coarse":(1.,32),"fine":(.5,64)}


def length(loss,z):
    a = loss*math.log(10)/10
    return -math.expm1(-a*z)/a if a else z


def point(pe,pl,theta,gamma,loss,bias):
    phi = theta+bias+gamma*(pl-pe)*length(loss,.1)
    return 2*math.sqrt(pe*pl)/(pe+pl)*math.cos(phi)


def integrate(num,den,t,width):
    # Gaussian blur followed by a finite rectangular gate with half endpoints.
    impulse = np.exp(-.5*(t/width)**2)
    gate = (abs(t)<25).astype(float)+.5*(abs(t)==25)
    weight = np.fft.ifft(np.fft.fft(np.fft.ifftshift(impulse))*np.fft.fft(gate)).real
    return float((weight*num).sum()/(weight*den).sum())


def analytic(pe,pl,theta,gamma,loss,width,bias,dt):
    t = np.arange(-1024,1024,dt)
    power = np.exp(-.5*(t/100)**2)
    phase = theta+bias+gamma*length(loss,.1)*(pl-pe)*power
    return integrate(2*math.sqrt(pe*pl)*power*np.cos(phase),(pe+pl)*power,t,width)


def read(pe,pl,theta,gamma,loss,beta,width,bias,dt,steps):
    t = np.arange(-1024,1024,dt)
    z = .1/steps
    k = 2*np.pi*np.fft.fftfreq(len(t),dt)
    half = np.exp(.25j*beta*k*k*z)
    damp = math.exp(-loss*math.log(10)/20*z)
    y = np.sqrt(np.array([pe,pl]))[:,None]*np.exp(-.25*(t/100)**2)
    for _ in range(steps):
        y = np.fft.ifft(np.fft.fft(y)*half)
        y *= damp*np.exp(1j*gamma*length(loss,z)*abs(y)**2)
        y = np.fft.ifft(np.fft.fft(y)*half)
    a,b = y
    num = 2*(np.exp(1j*(theta+bias))*b*a.conj()).real
    return integrate(num,abs(a)**2+abs(b)**2,t,width)


def trial(part):
    setup,m = part.split("_")
    g,loss,beta,width,bias,scale = SETTINGS[setup]
    out = {}
    for key,power in POWERS.items():
        for sign in ([1,-1] if power else [1]):
            pe,pl = .6-sign*power*scale/2,.6+sign*power*scale/2
            name = key+("Up" if sign==1 else "Down")
            vals = []
            for theta in (math.pi/3,-math.pi/3):
                args = pe,pl,theta,g,loss,beta,width,bias
                y = optic_check.reading(*args) if m=="rk" else read(*args,*GRIDS[m])
                vals.append([y,analytic(pe,pl,theta,g,loss,width,bias,.5),
                             point(pe,pl,theta,g,loss,bias)])
            out[name] = dict(powers=[pe,pl],values=vals,energy_pJ=(pe+pl)*100*math.sqrt(2*math.pi))
    return out


def assess(rows):
    assert len(rows)==21
    flags,panels = [],{}
    for setup in SETTINGS:
        records = {}
        for case in rows[setup+"_fine"]:
            a,b,c = [np.array(rows[setup+"_"+m][case]["values"]) for m in ("coarse","fine","rk")]
            err = 4*abs(a[:,0]-b[:,0])+1e-8
            delta = float(b[0,0]-b[1,0])
            budget = float(err.sum())
            low,high = abs(delta)-budget,abs(delta)+budget
            state = "overlap" if high<=.10 else "disjoint" if low>.10 else "open"
            item = dict(readings=b[:,0].tolist(),allowance=err.tolist(),contrast=delta,
                        margin=low-.10,decision=state,independent=float(max(abs(c[:,0]-b[:,0]))),
                        point_error=float(max(abs(b[:,2]-b[:,0])+err)),
                        dispersion=float(max(abs(b[:,1]-b[:,0]))))
            if setup=="nominal":
                gate = .5 if case.startswith("strong") else .25 if case.startswith("reserved") else 0
                failed = ((delta if case.endswith("Down") else -delta)-budget <= gate
                          if gate else state!="overlap")
                if failed or item["point_error"]>=.03:
                    flags.append(case)
            if setup=="linear" and abs(delta)>1e-9:
                flags.append("raw_linear_"+case)
            records[case] = item
        panels[setup] = records
    # Conditional limits for an independent reviewer. Instrument errors are additional.
    for case,data in panels["nominal"].items():
        center = np.array(data["readings"])
        data["extreme"] = float(max(np.max(abs(np.array(panels[setting][case]["readings"])-center))
                                    for setting in ("low","high")))
    panels["planning"] = dict(energy_pJ=rows["nominal_fine"]["evenUp"]["energy_pJ"],
        effective_metres=1000*length(1,.1),mean_mW_at_10MHz=rows["nominal_fine"]["evenUp"]["energy_pJ"]*.01,
        engineering_USD=80*100,consumables_USD=1500,
        academic_USD=80*100+1500+24*23+8*70+45,industrial_USD=80*100+1500+24*92+8*175+180)
    return panels,flags


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",trial(sys.argv[1]))
        verdict("diagnostic")
    else:
        recovery.finish("fibre",("fibre.py","optic_check.py"),"Fibre",assess)
