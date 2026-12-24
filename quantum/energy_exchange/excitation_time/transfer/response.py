"""Calibrated control runs and comparison with published time curves."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import curve_fit
from . import microwave as m
from .figures import DATA


def density(t, x, rates, amplitude):
    """Three-level resonant density matrix, with independent excited-state dephasing."""
    g,h,k,o = rates
    j = np.argmin(abs(x-.5))
    sigma = abs(t[j])/np.sqrt(-2*np.log(x[j]))
    def derivative(u,r):
        a,b,c,P,Q = r
        p = amplitude*np.exp(-.5*(u/sigma)**2)
        return (-h*a + .5*(p*(1-2*P-Q)+o*b),
                -k*b + .5*(p*c-o*a),
                -(h+k)*c + .5*(o*(P-Q)-p*b),
                p*a-o*c+2*g*Q-g*P, o*c-2*g*Q)
    sol = solve_ivp(derivative, (t[0],t[-1]), np.zeros(5), t_eval=t,
                    method="DOP853",rtol=1e-10,atol=1e-15,max_step=sigma/20)
    if not sol.success or np.min(sol.y[3:]) < -1e-8 or np.max(sol.y[3:].sum(0)) > 1+1e-8:
        raise ValueError("population")
    return x-2*g*sol.y[0]/amplitude


def printed_curves(device):
    pieces = []
    for line in (DATA/f"black{device}.txt").read_text().splitlines():
        toks = line.split()
        if toks[-1]=="cm":
            pos = np.array(toks[-3:-1],dtype=float)
            if pos[0]<1050:
                pieces.append([])
            pieces[-1].append(pos)
        elif toks[-1]=="l":
            pieces[-1].append(pos+np.array(toks[:2],dtype=float))
    out=[]
    for piece in pieces:
        x,y=np.array(piece).T
        # At segment joins the PDF restarts from an origin rounded separately
        # from the preceding vertex. Reject a reversal larger than 0.015 pt.
        if np.min(np.diff(x)) < -.015:
            raise ValueError(f"unexpected PDF segment reversal {np.min(np.diff(x))}")
        order=np.argsort(x,kind="stable")
        x,y=x[order],y[order]
        if device==1:
            out.append(((x-1209.8574)*1.2/(1352.6074-1067.1074),(y-84.2098)*10/199.88))
        else:
            out.append(((x-1182.6729)*5/(1353.6729-1068.5428),(y-79.3042)*2/184.88))
    return sorted(out,key=lambda item: max(item[1]),reverse=True)


def fit(t,y):
    # Fit the figure curve top with a Gaussian as a detector diagnostic.
    def gaussian(t,t0,width,amp,offset):
        return amp*np.exp(-.5*((t-t0)/width)**2)+offset
    p,_=curve_fit(gaussian,t,y,p0=(t[np.argmax(y)],(t.max()-t.min())/6,max(y),0.))
    return float(p[0])


def first():
    curves=m.vertices("first.txt")
    values={}
    for key,freq in (("1a",7.6057),("1b",7.799)):
        cells=[]
        for color in ("red","orange","green"):
            x,y=curves[color].T
            ghz=7.6+.25*(x+2.5-992.3691)/(1306.9991-992.3691)
            i=np.argmin(abs(ghz-freq))
            cells.append([float(ghz[i]),float((y[i]-94.5542)*30/(256.9342-94.5542))])
        values[key]=cells
    return values


def compare():
    controls = {}
    power = m.TAU*6.8363e14*10**((-162.3-30)/20)*1.e-6
    for i, row in enumerate(m.measurements()):
        t0,width,amp,offset,obs = m.calibration(i)
        tau = float(row["delay_ns"])
        rates=m.physical(i)
        t,x,y,ref = m.field(rates,width,.0005)
        ans=dict(observed=tau, refit_observation_ns=1000*(fit(*obs.T)-t0),
                 linear_peak_ns=m.peak(t,abs(y))*1000,
                 linear_fit_ns=fit(t,abs(y))*1000)
        lines=printed_curves(int(row['device']))
        # Plot order by amplitude. Both controls and both signals for Device 1.
        a,b = [(0,2),(1,3),(0,1),(0,2)][i]
        inp=fit(*lines[a])
        out=fit(*lines[b])
        ans.update(black_fit_ns=1000*(out-inp),black_peak_nV=float(max(lines[b][1])),
                   black_rms_over_input=float(np.sqrt(np.mean(
                       (obs[:,1]-np.interp(obs[:,0],*lines[b]))**2))/amp))
        if i<2:
            key=m.SETTINGS[i]
            pairs=first()[key]
            ans["nearest_circle_mhz"]=pairs
            ans["nearest_circle_ns"]=m.predict(m.tones((*[q[1] for q in pairs[:2]],0.)),
                                               width,.0005)["forward"]
        else:
            value = density(t,x,rates,power)
            ans.update(density_peak_ns=1000*m.peak(t,abs(value)),
                       density_fit_ns=1000*fit(t,abs(value)))
        controls[i]=ans
    return controls
