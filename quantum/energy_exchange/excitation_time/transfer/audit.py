"""Compare draw-by-draw against the original measurements and published curves."""
import numpy as np
from . import neutron as n
from . import response
from .figures import DATA


def neutron_curves():
    rows = {}
    for kind,bal,path,pts in n.path_rows():
        if kind.startswith("alt") or path:
            continue
        panels=(DATA/("curve_"+kind+".txt")).read_text().split("#")[1:]
        values=np.array([line.split()[:2] for line in panels[2*int(bal)].splitlines()
                         if line.strip()],dtype=float)
        if kind=="real":
            origin = 85.174569 if bal else 282.082155
            scale = 63.724138
        else:
            origin = 180.760776 if bal else 377.668362
            scale = 25.489655 if bal else 42.482759
        xp=(values[:,0]-103.085352)*np.pi/34.203740
        yp=(values[:,1]-origin)/scale
        ratio=1 if bal else .35
        expected=1/(1+np.sqrt(ratio)*np.exp(1j*xp))
        expected=expected.real if kind=="real" else expected.imag
        keep=(np.abs(yp)<4.9) & (np.abs(expected)<5)
        x,y,e=pts.T
        interp=np.interp(x,xp,yp)
        # Interpolation across a clipped pole is not a prediction.
        use=(np.abs(np.cos(x/2))>.2) if bal else np.ones(len(x),bool)
        mask=(e>0)&use
        rows[kind+str(bal)] = dict(curve_vertex_max=float(max(abs(yp[keep]-expected[keep]))),
            x=x.tolist(),obs=y.tolist(),errors=e.tolist(),reference=interp.tolist(),
            retained_indices=np.flatnonzero(mask).tolist(),
            reference_rms_z=float(np.sqrt(np.mean(((y[mask]-interp[mask])/e[mask])**2))))
    return rows


def main():
    import unittest
    from rip_queue.science import evidence, verdict
    from . import test_transfer
    tests = unittest.defaultTestLoader.loadTestsFromModule(test_transfer)
    if not unittest.TextTestRunner(verbosity=2).run(tests).wasSuccessful():
        raise AssertionError("checks failed")
    evidence("waveforms",response.compare())
    evidence("fringes",neutron_curves())
    verdict("diagnostic")


if __name__=="__main__":
    main()
