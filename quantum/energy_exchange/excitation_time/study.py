"""Rubidium excitation. Times in ns, phases in mrad, ratios dimensionless."""

import csv
from pathlib import Path
from types import SimpleNamespace
import numpy as np

DATA = Path(__file__).with_name("data")


def panels():
    # Plate coordinates are retained to permit independent axis audits.
    bars = np.loadtxt(DATA / "errorbars.txt").reshape(7, 36, 4)
    # Connecting lines can skip nearly collinear points. Read each square.
    baseline = np.loadtxt(DATA / "unconditional.txt").reshape(7, 36, 4, 2).mean(axis=2)
    curves = [np.fromstring(line, sep=" ").reshape(-1, 2)
              for line in (DATA / "reference.txt").read_text().splitlines()]
    series = [0., 0., 0.]
    result = {}
    with (DATA / "panels.csv").open() as f:
        for i, row in enumerate(csv.DictReader(f)):
            label = row.pop("panel")
            p = SimpleNamespace(**{key: float(v) for key, v in row.items()})
            # Fig 3 moves successive hollow markers by relative translations.
            group = 2 if label == "g" else i % 2
            series[group] += p.square_dy
            zero, unit = 231.743152, 231.743152 - 106.035543
            p.ratio = (.5*(p.yhi + p.ylo) - zero) / unit
            p.error = .5*(p.yhi - p.ylo) / unit
            p.reference = (series[group] - zero) / unit
            p.pulse = 10 + 5*(p.x3 - 97.166979)/(166.227807 - 97.166979)
            # Fig 2 uses downward y and the same horizontal scale on all panels.
            scale = p.mrad / (p.ytick - p.yzero)
            x, yl, xx, yh = bars[i].T
            np.testing.assert_allclose(x, xx, atol=.01)
            np.testing.assert_allclose(x, baseline[i, :, 0], atol=.01)
            p.t = (x - p.xzero) / .80006
            p.window = (np.array([p.xleft, p.xright]) - p.xzero) / .80006
            p.phase = (.5*(yl + yh) - p.yzero)*scale
            p.sem = .5*(yh - yl)*scale
            p.base = (baseline[i, :, 1] - p.yzero)*scale
            cx, cy = curves[i].T
            p.qm = (np.interp(x, cx, cy) - p.yzero)*scale
            result[label] = p
    return result


def exchange(sigma, od, cells, dt, half_span=1024):
    """Finite, causal resonant exchange in the frame of the free pulse.

    The FFT applies the discrete recursion with a long empty guard. The
    conjugate filter evaluates a derivative of the final readout offline.
    """
    t = np.arange(-half_span, half_span, dt)
    x = np.exp(-(t / (2*sigma))**2)
    x /= np.linalg.norm(x)
    r = np.sqrt(od/(4*cells))
    d = np.exp(-dt/52.)
    l = np.sqrt(1 - d*d)
    z = np.exp(-2j*np.pi*np.fft.rfftfreq(len(x)))
    memory = r*l*z/(1-d*z)
    leak = -r*l/(1-d*z)
    h = 1 - r*r*(1-d) - r*l*memory
    loss = np.sqrt(1-r*r)/r*(h-1)
    incident = np.fft.rfft(x)
    detected = incident * h**cells
    y = np.fft.irfft(detected)
    prob = float(y @ y)
    population = np.zeros_like(x)
    weak = np.zeros_like(x)
    lost = 0.
    downstream = detected
    # Propagate the detector sensitivity from last to first cell. Compute
    # each input from the incident pulse to avoid division by transmission.
    for j in reversed(range(cells)):
        field = incident * h**j
        a = np.fft.irfft(memory * field)
        side = np.fft.irfft(loss * field)
        lost += side @ side
        sensitivity = np.fft.irfft(leak.conj() * downstream)
        population += a*a
        weak += a*sensitivity/prob
        downstream = downstream * h.conj()
    return SimpleNamespace(t=t, population=population, weak=weak, transmission=prob,
                           delay=float(t @ (y*y) / prob - t @ (x*x)),
                           balance=float(prob + lost - 1))


def integrate(y, t):
    return float(np.sum((y[:-1] + y[1:]) * .5 * np.diff(t)))


def ratio(run, window):
    lo, hi = window
    t = np.r_[lo, run.t[(run.t > lo) & (run.t < hi)], hi]
    return (integrate(np.interp(t, run.t, run.weak), t)
            / integrate(np.interp(t, run.t, run.population), t))


def score(p):
    # Fixed settings. No scan over detector timing to select the best residual.
    run = exchange(p.pulse, p.od, 256, .25)
    model = ratio(run, p.window)
    change = {}
    for key, args in {
        "half_cells": (128, .25), "half_rate": (256, .5),
        "double_guard": (256, .25, 2048)
    }.items():
        change[key] = ratio(exchange(p.pulse, p.od, *args), p.window) - model
    scale = p.base.max() / run.population.max()
    uncond = scale*np.interp(p.t, run.t, run.population)
    selected = scale*np.interp(p.t, run.t, run.weak)
    keep = (p.t >= p.window[0]) & (p.t <= p.window[1])

    def sample_ratio(trace):
        return integrate(trace[keep], p.t[keep]) / integrate(p.base[keep], p.t[keep])

    def compare(value):
        return dict(predicted=float(value), residual=float(p.ratio - value),
                    z=float((p.ratio - value)/p.error))

    # Use the covariance-aware errors of Fig 3. The trace points are dependent.
    return dict(rms_label_ns=p.rms, rms_graph_ns=p.pulse, optical_depth=p.od,
                window_ns=p.window.tolist(), measured=p.ratio, sem=p.error,
                nonnegative_min_distance_se=max(0., -p.ratio/p.error),
                published=compare(p.reference), exchange=compare(model),
                change_in_ratio=change, timing_minus_plus_8_ns=[
                    ratio(run, p.window + shift) for shift in (-8, 8)],
                transmission=run.transmission, balance=run.balance,
                full_population_ns=float(run.population.sum()*.25),
                full_selected_ns=float(run.weak.sum()*.25),
                full_centroid_ns=run.delay,
                sampled_inside_window=dict(observed=sample_ratio(p.phase),
                                           published=sample_ratio(p.qm),
                                           exchange=sample_ratio(selected)),
                trace=dict(t_ns=p.t.tolist(), measured_mrad=p.phase.tolist(),
                           sem_mrad=p.sem.tolist(), unselected_mrad=p.base.tolist(),
                           exchange_unselected_mrad=uncond.tolist(),
                           published_mrad=p.qm.tolist(), exchange_mrad=selected.tolist(),
                           published_z=((p.phase-p.qm)/p.sem).tolist(),
                           exchange_z=((p.phase-selected)/p.sem).tolist()))


def main():
    import unittest
    from rip_queue.science import evidence, verdict
    from . import test_study
    suite = unittest.defaultTestLoader.loadTestsFromModule(test_study)
    if not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful():
        raise RuntimeError("excitation study checks failed")
    results = {label: score(p) for label, p in panels().items()}
    evidence("excitation", results)
    verdict("diagnostic")


if __name__ == "__main__":
    main()
