"""Characteristic line solver with a moving internal oscillator and flux monitors."""
import cmath
from math import cosh, exp, pi, sin, sinh, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar
from simulator.reflector import local, reflectivity
from .batch import HERE, run, tests

ENERGY = .01
G = {"narrow":.25, "unit":1., "four":4., "wide":16.}
FREQUENCIES = {"low":.5, "line":1., "high":2.}
PHASE = {"bright":1., "quarter":1j, "dark":-1., "offset":-cmath.exp(.01j), "imbalance":-.99}
CASES = {}
for mode in ("fixed", "free"):
    for width in (16,64):
        for f, omega in FREQUENCIES.items():
            for strength, g in G.items():
                CASES[f"{mode}-{width}-{f}-{strength}"] = (mode,width,omega,g,0.)
        for phase, gain in PHASE.items():
            CASES[f"{mode}-{width}-{phase}"] = (mode,width,1.,1.,gain)
        CASES[f"{mode}-{width}-empty"] = (mode,width,1.,0.,0.)


def spectral(duration, omega, g):
    """Fourier transform of a centred cos² window, independent of ODE evolution."""
    t,w = np.polynomial.legendre.leggauss(40)
    offset = np.arange(-128,128)[:,None]+(1+t)/2
    transform = .5*np.sinc(offset)+.25*(np.sinc(offset-1)+np.sinc(offset+1))
    frequency = omega+offset*(2*pi/duration)
    weights = (8/3)*transform**2*w/2
    r = (g*frequency)**2/((1-frequency**2)**2+(g*frequency)**2)
    return dict(fraction=float(np.sum(weights*r)), area=float(weights.sum()))


def solve(mode,width,omega,g,gain,tol):
    free = mode == "free"
    duration = width*pi
    lam = sqrt(2*g)
    scale = sqrt(ENERGY*8/(3*duration))
    energy = ENERGY*(1+abs(gain)**2)
    momentum = ENERGY*(1-abs(gain)**2)

    def wave(s):
        if 0 < s < duration:
            return scale*sin(pi*s/duration)**2*cmath.exp(-1j*omega*s)
        return 0j

    def rhs(_, y):
        u,v,eta,x,z,dx,dz = y[:7]
        plus,minus = exp(eta),exp(-eta)
        a,b = minus*wave(u),plus*gain*wave(v)
        dv,c,acc,force = local(a,b,complex(x,z),complex(dx,dz),lam,free)
        out_r,out_l = plus*abs(a+c)**2,minus*abs(b+c)**2
        return [minus, plus, acc, dx, dz, dv.real, dv.imag, out_r, out_l, v*out_l,
                plus*abs(a)**2, minus*abs(b)**2, 0. if free else force]

    sol = solve_ivp(rhs, (0.,duration+800), np.zeros(13), method="DOP853", rtol=tol,
                    atol=tol*1.e-4, max_step=.6 if tol>1.e-9 else .3, dense_output=True)
    if not sol.success:
        raise ArithmeticError(sol.message)
    u,v,eta,x,z,dx,dz,out_r,out_l,centroid,in_r,in_l,support = sol.y
    stored = (x*x+z*z+dx*dx+dz*dz)/2
    kinetic = (1+stored)*2*np.sinh(eta/2)**2
    energy_defect = out_r+out_l+stored+kinetic-in_r-in_l
    p_defect = out_r-out_l+(1+stored)*np.sinh(eta)+support-in_r+in_l

    def excitation(t):
        values = sol.sol(t)[3:7]
        return float(values@values/2)

    j = int(np.argmax(stored))
    peak_time = float(sol.t[j])
    peak = float(stored[j])
    if 0 < j < len(sol.t)-1:
        opt = minimize_scalar(lambda t:-excitation(t),bounds=(sol.t[j-1], sol.t[j+1]),
                              method="bounded",options={"xatol":1.e-10})
        if -opt.fun > peak:
            peak_time,peak = float(opt.x),float(-opt.fun)
    return dict(tolerance=tol, evaluations=sol.nfev, incident=energy,
                end_u=float(u[-1]), end_v=float(v[-1]), support=float(support[-1]),
                out_left=float(out_l[-1]), out_right=float(out_r[-1]),
                left_fraction=float(out_l[-1]/energy), right_fraction=float(out_r[-1]/energy),
                delay=float(centroid[-1]/out_l[-1]-duration/2) if gain==0 and g else None,
                peak=peak, peak_time=peak_time, peak_fraction=peak/energy,
                decay=[excitation(duration+t) for t in (0,1,5,20,100,800)],
                final_stored=float(stored[-1]), kinetic=float(kinetic[-1]),
                impulse=(1+float(stored[-1]))*sinh(eta[-1]),
                energy_error=float(np.max(abs(energy_defect))/energy),
                momentum_error=float(np.max(abs(p_defect))/energy),
                input_error=max(abs(float(in_r[-1]+in_l[-1])-energy),
                                abs(float(in_r[-1]-in_l[-1])-momentum))/energy,
                final_energy_error=float(energy_defect[-1]), final_momentum_error=float(p_defect[-1]))


def evaluate(part):
    if part=="tests":
        return tests("simulator.test_reflector", "simulator.test_relational")
    mode,width,omega,g,gain = CASES[part]
    coarse, fine = [solve(*CASES[part],tol) for tol in (2.e-8,2.e-11)]
    errors = {key:max(fine[key],coarse[key]) for key in ("energy_error","momentum_error","input_error")}
    errors["refine"] = max(abs(fine[k]-coarse[k]) for k in ("left_fraction","right_fraction"))
    spec = None
    if mode=="fixed" and not gain and g:
        spec = spectral(width*pi,omega,g)
        errors["spectrum"] = abs(spec["fraction"]-fine["left_fraction"])
        errors["spectral_area"] = abs(spec["area"]-1)
    flags = [k for k,x in errors.items() if not x < 1.e-6]
    if (gain == -1 or g==0) and not fine["peak_fraction"] < 1.e-12:
        flags.append("dark response")
    if gain not in (0,-1) and not fine["peak_fraction"] > 1.e-12:
        flags.append("no response")
    return dict(coarse=coarse,fine=fine,errors=errors,spectrum=spec,flags=flags)


def review(rows):
    flags,phases,approach = [],{},{}
    for width in (16,64):
        for mode in ("fixed","free"):
            name = f"{mode}-{width}"
            peaks = {k:rows[f"{name}-{k}"]["fine"]["peak"] for k in PHASE}
            peaks["ratio"] = peaks["quarter"]/peaks["bright"]
            phases[name] = peaks
            if mode=="fixed" and not abs(peaks["ratio"]-.5)<1.e-6:
                flags.append(name)
        ideal = ENERGY/(1+2*ENERGY)
        signed = [rows[f"free-{width}-line-{k}"]["fine"]["out_left"]/ideal-1 for k in G]
        approach[str(width)] = signed
        if not all(abs(x)>abs(y) for x,y in zip(signed,signed[1:])):
            flags.append(f"trend {width}")
    errors = {k:max(row["errors"].get(k,0.) for part,row in rows.items() if part in CASES)
              for k in ("energy_error","momentum_error","input_error","refine","spectrum","spectral_area")}
    spectra = [[w,reflectivity(w,1.),reflectivity(w,1.,True)] for w in (0.,.01,.5,1.,2.,10.)]
    return dict(flags=flags,peak_energies=phases,signed_fraction_from_ideal=approach,
                maxima=errors,frequency_derivative_direct=spectra)


if __name__ == "__main__":
    run("mirror-field", (*CASES,"tests"), [HERE/"protocol.md", HERE/"protocol-push.json",
        "simulator/reflector.py","simulator/relational.py","simulator/test_reflector.py",
        "simulator/test_relational.py","simulator/world.py"], evaluate, review)
