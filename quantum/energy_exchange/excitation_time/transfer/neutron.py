"""Forward coherent path experiment. Inputs are error-bar vertices in PDF points."""
from pathlib import Path
import numpy as np
from .figures import DATA


def records(name):
    result = []
    for panel in (DATA / (name+".txt")).read_text().split("#"):
        if not panel.strip():
            continue
        coords = np.array([line.split()[:2] for line in panel.splitlines() if line.strip()],
                          dtype=float).reshape(-1, 2, 2)
        np.testing.assert_allclose(coords[:,0,0],coords[:,1,0])
        result.append(np.column_stack((coords[:,0,0],coords[:,:,1].mean(axis=1),
                                       np.diff(coords[:,:,1],axis=1)[:,0]/2)))
    return result


def axis(bar, x0, dx, y0, dy, bias=0):
    x,y,e = bar.T
    return np.column_stack(((x-x0)*np.pi/dx, bias+(y-y0)/dy, e/abs(dy)))


def counts():
    # Fig 3 counts, two distinct vertical scales for the two ports.
    a,b = records("Measurement_example_next_setup_0")
    return (axis(a,159.706104,59.936831,241.315232,40.28193/200,350),
            axis(b,159.706104,59.936831,103.109758,40.604302/200,350))


def ports(phi, ratio):
    # Phase plate then 50:50 recombination of two paths.
    incident = 1/np.sqrt(2*(1+ratio))
    returning = incident*np.sqrt(ratio)*np.exp(1j*phi)
    return abs(incident+returning)**2, abs(incident-returning)**2


def pointer(phi, ratio, turn):
    # Rotate a two-component tag on path 1, analyze at 0 and pi/2.
    a = np.cos(turn)+np.sqrt(ratio)*np.exp(1j*phi)
    b = np.sin(turn)

    def difference(q):
        return (abs(a+q*b)**2-abs(a-q*b)**2)/(4*turn*(abs(a)**2+b*b))

    return difference(1.) - 1j*difference(1j)


def fit_counts(parity, free_phase):
    # Calibration uses only alternate phases from the same two detector scans.
    a,b = counts()
    phi = a[:,0]
    train = np.arange(len(phi))%2 == parity
    # Fit a common visibility and phase, independent detector throughputs.
    from scipy.optimize import least_squares
    def prediction(v, coherent=True):
        ga,gb,contrast = v[:3]
        delta = v[3] if free_phase else 0
        p,q = ports(phi+delta,1)
        if not coherent:
            contrast = 0.
        return np.array([ga*(1+contrast*(2*p-1)),gb*(1+contrast*(2*q-1))])
    data = np.array([a[:,1],b[:,1]])
    err = np.array([a[:,2],b[:,2]])
    pars = least_squares(lambda v: ((data-prediction(v))/err)[:,train].ravel(),
                         [400.,400.,.8]+([0.] if free_phase else []),
                         bounds=([0,0,0]+([-np.pi] if free_phase else []),
                                 [np.inf,np.inf,1]+([np.pi] if free_phase else []))).x
    pred = prediction(pars)
    # Independent conventional intensity formula with the same nuisance fit.
    ref = pars[:2,None]*(1 + np.array([[1.],[-1.]])*pars[2]*
                          np.cos(phi+(pars[3] if free_phase else 0)))
    np.testing.assert_allclose(pred, ref, atol=1e-8)
    # Give the incoherent control its own best constant per detector.
    base = np.average(data[:,train],weights=err[:,train]**-2,axis=1)[:,None]
    def report(y):
        z = (data-y)/err
        return dict(z=z.tolist(), rms_test=float(np.sqrt(np.mean(z[:,~train]**2))),
                    worst_test=float(np.max(abs(z[:,~train]))))
    return dict(train=train.tolist(),phi=phi.tolist(),observed=data.tolist(),err=err.tolist(),
                parameters=pars.tolist(),forward=pred.tolist(),reference=ref.tolist(),
                coherent=report(pred),no_phase=report(base),constant=base.ravel().tolist())


def example():
    # Fig 4 uses a separate unbalanced preparation. Keep the two raw port
    # contrasts before applying the visibility correction.
    real = records("Measurement_example_and_wv_real")
    imag = records("Measurement_example_and_wv_imag")
    series = []
    for pts, shift, phase in [(real,0,0.),([imag[1],imag[0],imag[2]],2.25,np.pi/2)]:
        plus,minus = [axis(p,132.467786+shift,43.049028,y0,.3168,250)[0]
                      for p,y0 in zip(pts,[332.0965,221.2165])]
        x = plus[0]
        u,v = ports(x+phase,.35)
        actual = (plus[1]-minus[1])/(plus[1]+minus[1])
        series.append(dict(delta=phase,plus=plus.tolist(),minus=minus.tolist(),
                           measured_contrast=float(actual),ideal_contrast=float(u-v),
                           implied_visibility=float(actual/(u-v))))
    return series


def path_rows():
    for cat, base, n, y0, dy in [
        ("real", "Results_wv_real", 4, [282.082155,85.174569],[63.724138]*2),
        ("imag", "Results_wv_imag", 4, [377.668362,180.760776],[42.482759,25.489655]),
        ("alt_bal", "Results_wv_real_different_method_balanced",2,[145.7125],[61.6]),
        ("alt_unbal", "Results_wv_real_different_method_unbalanced",2,[145.7125],[61.6])]:
        group = records(base)
        if len(group) != n:
            raise ValueError(base)
        for i,p in enumerate(group):
            row, path = divmod(i,2)
            balanced = bool(row) if n==4 else cat=="alt_bal"
            x0 = (103.085352 if n==4 else 101.413477) + 111.6*path
            pts = axis(p,x0,34.203740,y0[row],dy[row])
            yield cat,balanced,path,pts


def analyze():
    results = {}
    for cat,bal,path,pts in path_rows():
        x,y,e = pts.T
        ratio = 1. if bal else .35
        val = pointer(x,ratio,1e-6)
        reference = 1/(1+np.sqrt(ratio)*np.exp(1j*x))
        if path:
            val,reference = 1-val,1-reference
        pred,ref = [(v.imag if cat=="imag" else v.real) for v in (val,reference)]
        key = f"{cat}_{'equal' if bal else 'unequal'}_{path+1}"
        valid = e>0
        z = np.divide(y-pred,e,out=np.zeros_like(e),where=valid)
        results[key]=dict(x=x.tolist(),obs=y.tolist(),errors=e.tolist(),forward=pred.tolist(),
                          standard=ref.tolist(),z=[float(v) if ok else None for v,ok in zip(z,valid)],
                          unscored=int(sum(~valid)),outside_two=int(sum(abs(z)>2)),
                          max_abs_z=float(max(abs(z))),minimum=float(y.min()),maximum=float(y.max()))
    return dict(paths=results,example=example(),calibration=[
        fit_counts(i,shift) for shift in (False,True) for i in (0,1)])
