"""Two actuator histories in exactly the same unrestricted medium."""
from math import ceil, pi, sqrt
from pathlib import Path
import json
import numpy as np
from scipy.special import j0
from . import arrival as a, wait

MODES = ("cosine", "smooth")
A, R, T = a.A, a.R, wait.T


def transform(mode, x):
    def sinc(y):
        return np.sinc(y/(2*pi))
    if mode == "cosine":
        return pi/4*(sinc(x-pi)+sinc(x+pi))
    if mode != "smooth":
        raise ValueError(mode)
    return sinc(x)+2/3*(sinc(x-2*pi)+sinc(x+2*pi))+1/6*(sinc(x-4*pi)+sinc(x+4*pi))


def bound(mode, x):
    if mode == "cosine":
        return min(1., pi**2/(x*x-pi**2)) if x > pi else 1.
    if x <= 4*pi:
        return 1.
    return min(1., 128*pi**4/(x*(x*x-4*pi**2)*(x*x-16*pi**2)))


def primitive(t, tau):
    y = np.clip(t/tau, 0., 1.)
    return tau*(y*y/2+(np.cos(2*pi*y)-1)/(3*pi**2)+(1-np.cos(4*pi*y))/(48*pi**2))+np.maximum(t-tau, 0.)


def field(mode, gaps, tau, delay, duration):
    start = tau+R+A+delay
    if mode == "cosine":
        return a.response(gaps, tau, start, duration, 768)
    x, w = a.rule(768)
    result = np.zeros_like(gaps)
    end = start+duration
    for sign, edge in ((1, R-A), (-1, R+A)):
        knots = sorted({edge, start-tau, end-tau, start, end})
        for l, r in zip(knots, knots[1:]):
            s = l+(r-l)*x
            if duration:
                window = (primitive(end-s, tau)-primitive(start-s, tau))/duration
            else:
                y = np.clip((start-s)/tau, 0., 1.)
                window = y-2*np.sin(2*pi*y)/(3*pi)+np.sin(4*pi*y)/(12*pi)
            propagator = j0(np.outer(gaps, np.sqrt((s-edge)*(s+edge))))
            result += sign*(r-l)*(propagator@(window*w))/(2*A)
    return result


def spectral(mu, tau, cutoff):
    panels = ceil(cutoff*(2*R+2*A+T+tau+max(wait.DELAYS))/(2*pi))
    x, w = a.rule(12)
    k = (np.arange(panels)[:, None]+x)*(cutoff/panels)
    omega = np.hypot(mu, k)
    transfer = np.stack([transform(m, omega*tau) for m in MODES])
    z = -2*cutoff/(pi*A*panels)*w*np.sin(k*A)*np.sin(k*R)/omega**2
    z = (transfer*z*np.sinc(T*omega/(2*pi))).reshape(2, -1)
    excess = cutoff/panels/(pi*A**2)*np.sum((transfer*np.sin(k*A)/omega)**2*w, axis=(1, 2))
    values = np.zeros((2, len(wait.DELAYS)))
    if mu:
        for j in range(0, len(wait.DELAYS), 32):
            centers = wait.DELAYS[j:j+32]+R+A+(T+tau)/2
            values[:, j:j+32] = z@np.cos(np.outer(centers, omega)).T
    return values, excess


def observed(mode, raw, j, gaps, coeff, beat):
    pair = raw["windows"]["late"]["pairs"][j]
    gap = pair["gap"]
    gain = raw["gain"]*raw["mass"]/R
    flat = a.measure(T*gap, gap, gap)
    levels = [gap*(1-gain*(coeff@field(mode, gaps, raw["tau"], w, 0.))) for w in (47., 47.+T)]
    on = a.measure(T*gap*(1-gain*beat), *levels)
    recovered = (a.read(flat["bit"])-a.read(on["bit"]))/(gain*T*gap)
    return dict(flat=flat["bit"], on=on, value=recovered, error=abs(recovered-beat))


def trial(kind, held, tau, cutoff):
    key = f"{kind}-free-{tau}-{held}-768"
    path = Path(__file__).parent
    raw = json.loads((path/"arrivals.json").read_bytes())["results"][key]
    gaps = np.array([w["gap"] for w in raw["work"]])
    coeff = np.array(raw["coefficients"])
    traces, energies = zip(*(spectral(mu, tau, cutoff) for mu in gaps))
    flags, arms = [], {}
    for idx, mode in enumerate(MODES):
        limits, energy_bounds = [], []
        for mu, energy in zip(gaps, raw["work"]):
            cap = energy["static"]*bound(mode, mu*tau)**2
            energy_bounds.append(cap)
            limits.append(sqrt(2*cap*a.self_green(mu, R))*min(1., 2/(mu*T)) if mu else 0.)
        deviations = coeff@np.array(traces)[:, idx]
        envelope = abs(coeff)@limits
        excess = np.array(energies)[:, idx]
        if np.max(excess-energy_bounds) > 1e-10:
            flags.append("energy-"+mode)
        if mode == "cosine" and np.max(abs(envelope-raw["envelope"])) > 1e-9:
            flags.append("original-bound")
        if mode == "smooth" and tau == 128 and max(envelope) >= .00072:
            flags.append("smooth-bound")
        pairs = []
        for j, series in enumerate(deviations):
            target = raw["target"][j]
            worst = int(np.argmax(abs(series)))
            selected = sorted({0, 188, 256, worst})
            direct = {str(k): coeff[j]@field(mode, gaps, tau, k/4, T)-target for k in selected}
            record = observed(mode, raw, j, gaps, coeff[j], direct["188"]+target)
            error = max(abs(series[k]-direct[str(k)]) for k in selected)
            if error >= 1e-6 or record["error"] >= 1e-6 or abs(series[worst]) > envelope[j]+1e-6:
                flags.append("check-"+mode)
            if mode == "cosine" and tau == 128:
                # The issued delay grid ends at 32. Compare refinements to its finest trace.
                reference = min(cutoff, 32)
                old = json.loads((path/"delays.json").read_bytes())["results"][f"{kind}-free-{held}-{reference}"]
                if max(abs(series-old["pairs"][j]["series"])) >= 1e-6:
                    flags.append("original-grid")
            pairs.append(dict(series=series.tolist(), worst=worst, target=target,
                              envelope=envelope[j], direct=direct, check=error, detector=record))
        arms[mode] = dict(pairs=pairs, excess=excess.tolist(), bounds=energy_bounds,
                          peak=(pi/2 if idx == 0 else 8/3)/tau)
    return dict(source=key, tau=tau, cutoff=cutoff, arms=arms, flags=flags)
