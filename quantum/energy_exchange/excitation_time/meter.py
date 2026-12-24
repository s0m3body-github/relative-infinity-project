"""An explicitly forward, two-channel weak pointer. No final-state input."""
import numpy as np
from scipy.signal import lfilter


def ports(z):
    """The real and imaginary parts are two real pointer amplitudes."""
    return np.stack(((z.real + z.imag)**2, (z.real - z.imag)**2), axis=-1)/2


def two_paths(theta):
    # Preparation (sqrt(2/3), sqrt(1/3)). Read in an orthonormal basis.
    tag = np.exp(1j*theta)
    return ports((2-tag)/3), ports(np.sqrt(2)*(1+tag)/3)


def read(pair, gain):
    return float((pair[0]-pair[1]) / (2*gain*(pair[0]+pair[1])))


def cascade(t, incident, od, cells, angle):
    """Chronological recurrence per cell. The two side counts never re-enter."""
    r = np.sqrt(od/(4*cells))
    s = np.sqrt(1-r*r)
    d = np.exp(-(t[1]-t[0])/52.)
    l = np.sqrt(1-d*d)
    # Rotating coordinates let a causal one-pole filter implement
    # m[n] = R(angle[n]) * (d*m[n-1] + l*r*x[n-1]), m[0]=0.
    q = np.exp(1j*np.cumsum(angle))
    field = incident
    scattered = np.zeros((len(t), 2))
    for _ in range(cells):
        m = q*lfilter([0., l*r], [1., -d], field * q.conj())
        bright = d*r*field - l*m
        scattered += ports(s*bright - s*r*field)
        field = r*bright + s*s*field
    return np.stack((ports(field), scattered), axis=1)


def forward(sigma, od, window, gain, cells=256, dt=.25):
    t = np.arange(-1024., 1024., dt)
    x = np.exp(-(t/(2*sigma))**2)
    x /= np.linalg.norm(x)
    # Nonnegative duration assigned to each sample by a clipped trapezoid.
    lo, hi = window
    left = np.clip((lo-t[:-1])/dt, 0, 1)
    right = np.clip((hi-t[:-1])/dt, 0, 1)
    weights = .5*dt*(right**2 - left**2)
    widths = np.r_[dt*(right-left)-weights, 0.] + np.r_[0., weights]
    if min(widths) < -1e-13 or abs(widths.sum() - (hi-lo)) > 1e-10:
        raise ValueError("invalid gate")
    through, other = cascade(t, x, od, cells, gain*widths.clip(min=0)).sum(axis=0)
    total = through + other
    return dict(through=through.tolist(), other=other.tolist(),
                balance=float(sum(total)-1), all_ns=read(total, gain),
                selected_ns=read(through, gain), other_ns=read(other, gain),
                ratio=read(through, gain)/read(total, gain))


def earlier_protocol():
    # Nominal Sinclair Fig. 3. Approximate the fitted peak by the model's
    # unselected profile, with an independent cubic background in each fit.
    from .study import exchange, panels
    run = exchange(10., 4., 256, .25)

    def peak(offset):
        t = 16.*np.arange(36) - 252 + offset
        base = np.interp(t, run.t, run.population)
        y = np.interp(t, run.t, run.weak)
        design = np.column_stack((base, np.vander(t/300, 4)))
        return float(np.linalg.lstsq(design, y, rcond=None)[0][0])

    value = peak(0)
    return dict(measured=.77, sem=.16, peak=value, z=(.77-value)/.16,
                shift_ns=list(range(-8, 9)), sensitivity=[peak(i) for i in range(-8,9)],
                same_input_window=forward(10., 4., panels()['b'].window, 1e-5)["ratio"])


def replay():
    import unittest
    from . import study, test_meter, test_study, audit
    suite = unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(mod)
                               for mod in (test_study, test_meter))
    if not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful():
        raise RuntimeError("forward meter checks failed")
    results = {}
    for key, p in study.panels().items():
        model = study.score(p)
        first = forward(p.pulse, p.od, p.window, 1e-5)
        second = forward(p.pulse, p.od, p.window, 1e-3)
        difference = first["ratio"] - model["exchange"]["predicted"]
        if abs(difference) > 1.e-5 or abs(first["balance"]) > 1.e-10:
            raise ValueError("forward and derivative checks disagree")
        extra = audit.audit(p)
        delta = abs(extra["reductions"]["linear"] - p.ratio)
        if (key == "g" and not .12 < delta < .14) or (key != "g" and delta >= .005):
            raise ValueError(f"{key} integration audit changed")
        if abs(extra["fine_grid_ratio"] - first["ratio"]) >= .004:
            raise ValueError(f"{key} grid sensitivity changed")
        results[key] = dict(model, audit=extra,
                            weak_meter=first, stronger_meter=second,
                            forward_minus_derivative=difference)
        if key == "g":
            chart = audit.trace_chart(p, model["trace"])
    return results, earlier_protocol(), chart


def main():
    from rip_queue.science import evidence, verdict
    results, peak, chart = replay()
    evidence("figure", dict(svg=chart))
    evidence("excitation", results)
    evidence("peak", peak)
    verdict("diagnostic")


if __name__ == "__main__":
    main()
