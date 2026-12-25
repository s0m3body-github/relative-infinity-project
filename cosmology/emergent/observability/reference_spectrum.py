"""Before and after the free interval, using only the archived release states."""
import json
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import rotor_balance as hist, local


def spectrum(phi,n):
    power = abs(np.fft.fft(np.exp(1j*phi))/len(phi))**2
    freq = abs(np.fft.fftfreq(len(phi),1/n))
    def tail(cut):
        return float(power[freq>cut].sum())
    return dict(total=float(power.sum()),upper_third=tail(n/3),above_16=tail(16),
                above_32=tail(32),above_64=tail(64),
                bins=[tail(k)-tail(k+1) for k in range(n//2)],dc=float(power[0]))


def coast(n,b,phi,ell,t):
    dx = local.Fourier(len(phi),n).dx
    end = phi+b*t*ell
    grad = dx(end)
    return dict(**spectrum(end,n),gradient_peak=float(abs(grad).max()),
                gradient_error=float(abs(grad-dx(phi)-b*t*dx(ell)).max()),
                phase_step=float(abs(np.diff(end,append=end[0])).max()),
                gradient_per_nyquist=float(abs(grad).max()/(n*np.pi)))


def main():
    rows,ids = hist.load_rows("-start",hist.STARTS)
    earlier = json.loads((local.AREA/"rotor_balance_results.json").read_bytes())
    reports,flags = {},[]
    for label,item in rows.items():
        b,n,_ = map(int,label.split("_"))
        state = list(map(np.array,item["state"]))
        for t in (0,24):
            key = label+"_"+str(t)
            entry = coast(n,b,*state,t)
            entry["momentum"] = {s:earlier["panel"][key+"_"+s]["at_peak"]["observed"]
                                 for s in ("plus","minus")}
            reports[key] = entry
            if abs(entry["total"]-1)>1e-12 or entry["gradient_error"]>1e-8:
                flags.append(key)
    tests = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromName(
        __package__+".test_reference_spectrum"))
    if not tests.wasSuccessful():
        flags.append("tests")
    files = ("weak-forecast.md","public_weak_push.json","reference_spectrum.py",
             "test_reference_spectrum.py","rotor_balance_results.json")
    evidence("summary",dict(inputs=ids,sources={k:sha(local.AREA/k) for k in files},flags=flags,
                             tests=tests.testsRun,reports=reports))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    main()
