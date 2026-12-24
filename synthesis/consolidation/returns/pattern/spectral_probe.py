"""Audit solver proposals without integrating outside the scan domain."""
from unittest.mock import patch
import numpy as np
from rip_queue.science import evidence, verdict
from . import moving_zeros as z


def inspect(sep,j):
    history = []
    calls = 0
    abort = ""
    original = z.transmit
    def audit(wave,L,a,tol):
        nonlocal calls
        calls += 1
        if len(a)==1:
            history.append([float(a[0].real),float(a[0].imag)])
        if not np.all(np.isfinite(a)) or max(abs(a.real))>1. or max(abs(a.imag))>.8:
            raise RuntimeError("root iteration escaped domain")
        def bounded(t):
            nonlocal num
            num += 1
            if num>12000:
                raise RuntimeError("excessive integration steps")
            return wave(t)
        num = 0
        return original(bounded,L,a,tol)
    with patch.object(z,"transmit",audit):
        try:
            z.run(sep,j,"32")
        except RuntimeError as err:
            abort = str(err)
    return dict(separation=sep,phase=j,abort=abort,calls=calls,iterates=history)


if __name__=="__main__":
    evidence("reading",[inspect("12","8"),inspect("11","3"),inspect("12","0")])
    verdict("diagnostic")
