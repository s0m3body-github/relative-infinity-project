"""Compare forward pulses with shared settings and three fixed observer rules."""
import sys
import unittest

import numpy as np
from scipy.signal import find_peaks
from rip_queue.science import evidence, verdict
from . import budget, microwave as m, response

# Frozen from the modulus only, signed-budget reduction 285be35e.
OFFSET_DB = .04841131038531525


def readout(t, y):
    envelope = abs(y)
    energy = envelope**2
    peaks = find_peaks(envelope, prominence=.01*max(envelope))[0]
    return dict(peak=m.peak(t, envelope)*1000,
                centroid=float(1000*np.sum(t*energy)/energy.sum()),
                gaussian=1000*response.fit(t, envelope),
                lobes_ns=(t[peaks]*1000).tolist())


def predict(p, dt):
    rates = m.tones(m.RATES["2"], p)
    sigma = m.calibration(2)[1]
    t, x, y, ref = m.field(rates, sigma, dt)
    probe = m.TAU*6.8363e14*10**((-162.3-30)/20)*1.e-6
    density = response.density(t, x, rates, probe)
    linear = readout(t, y)
    return dict(power_dbm=float(p), linear=linear, density=readout(t, density),
                crosscheck_ns=abs(linear["peak"]-1000*m.peak(t, abs(ref))))


def block(i):
    powers, modulus, _, data, widths = budget.sweep()
    p = powers[i]
    choices = {"vertices": p, "modulus": p + OFFSET_DB, "labels": -152.1 + i}
    trials = {key: predict(power, .001) for key, power in choices.items()}
    return dict(i=i, observed=float(data[i]), width=float(widths[i]),
                magnitude=float(modulus[i]), trials=trials)


def reduce_runs(rows):
    if sorted(rows) != list(range(26)):
        raise ValueError("incomplete scan")
    ordered = [rows[i] for i in range(26)]
    y = np.array([a["observed"] for a in ordered])
    # Use the measured reflection magnitude alone to mark the region of
    # extinction. Always keep the full set as the main result.
    near = np.array([a["magnitude"] < .1 for a in ordered])
    scores = {}
    for mode in ordered[0]["trials"]:
        for physical in ("linear", "density"):
            for method in ("peak", "centroid", "gaussian"):
                predicted = np.array([a["trials"][mode][physical][method] for a in ordered])
                r = y - predicted
                scores["/".join((mode, physical, method))] = dict(
                    rms_ns=float(np.mean(r**2)**.5), median_abs_ns=float(np.median(abs(r))),
                    far_rms_ns=float(np.mean(r[~near]**2)**.5),
                    near_rms_ns=float(np.mean(r[near]**2)**.5),
                    sign_matches=int((y*predicted > 0).sum()), residuals_ns=r.tolist())
    return dict(settings=ordered, low_reflection=np.flatnonzero(near).tolist(), scores=scores)


def main(key):
    if key == "score":
        from rip_queue.parallel_reductions import parents
        packets, hashes = parents("signed-readout")
        rows = {int(a["block"]): body["readout.json"] for a, body in packets}
        evidence("joint", dict(inputs=hashes, **reduce_runs(rows)))
    else:
        from .test_readout import ReadoutTest
        suite = unittest.defaultTestLoader.loadTestsFromTestCase(ReadoutTest)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise AssertionError("readout regression")
        evidence("readout", block(int(key)))
    verdict("diagnostic")


if __name__ == "__main__":
    main(sys.argv[1])
