"""One excitation on the published real path, including the readout reference."""
import csv
from pathlib import Path
import numpy as np
from scipy.fft import dst
from gravity.quantum_exchange.triangle import registers
from .batch import main

J = 2*np.pi*.002
PAIRS = ((0,1),(0,2),(1,2))


def reference(phase, start, t):
    # The B phase defines zero. A leads B by phase quarter turns.
    a = 1j**phase
    h = np.array([[0,1,1],[1,0,a.conjugate()],[1,a,0]],complex)
    d, q = np.linalg.eigh(h)
    psi = (np.exp(-1j*J*t[:,None]*d)*q[start-1].conj())@q.T
    return psi[:,:,None]*psi[:,None,:].conj()


def dephase(rho):
    return rho*np.eye(3)


def propagate(n, span, phase, start, t, *, detector=False):
    # Joint state with energy labels M=2n,...,2n+span. The same A envelope
    # in each sector. B contains M-a-(site==3). No incoherent path resets.
    re, im = registers.packet(n,phase)
    a = (np.array(re)+1j*np.array(im))[1::3]
    a /= np.linalg.norm(a)
    coef = np.sin(np.pi*np.arange(1,span+2)/(span+2))
    coef /= np.linalg.norm(coef)
    rho = np.zeros((len(t),3,3),complex)
    joint = np.zeros_like(rho)
    previous = None
    for k, weight in enumerate(coef):
        m = 2*n+k
        length = 3*m+2
        ket = np.zeros(length,complex)
        origin = (1,0,2)[start-1]
        ket[origin::3][:2*n] = weight*a[:2*n]  # terminal a=2n has zero amplitude
        lam = 2*np.cos(np.pi*np.arange(1,length+1)/(length+1))
        v = dst(np.exp(-1j*J*t[:,None]*lam)*dst(ket,type=1,norm="ortho"),
                type=1,axis=1,norm="ortho")
        cell = np.stack((v[:,1::3],v[:,0::3],np.pad(v[:,2::3],((0,0),(0,1)))),axis=1)
        same = np.einsum("tsi,tui->tsu",cell,cell.conj())
        # Within a sector compare configurations connected by a B shift.
        joint += same
        rho[:,:2,:2] += same[:,:2,:2]
        rho[:,2,2] += same[:,2,2]
        if previous is not None:
            # At equal (A,B), site 3 belongs to the NEXT total-energy sector.
            rho[:,:2,2] += np.einsum("tsi,ti->ts",previous,cell[:,2,:-1].conj())
        previous = cell[:,:2].copy()
    rho[:,2,:2] = rho[:,:2,2].conj()
    if not np.allclose(rho.trace(axis1=1,axis2=2),1,rtol=0,atol=2e-12):
        raise ValueError("Lost probability")
    return (rho,joint) if detector else rho


def population(rho):
    return rho.diagonal(axis1=1,axis2=2).real


def purity(p):
    return p*p+(1-p)**2


def measurements(rho):
    # In the interaction frame, Yi|0> = i|1>. Order 12,13,23.
    return [[float(2*rho[i,j].real),float(-2*rho[i,j].imag)] for i,j in PAIRS]


def run(n, span, phase, start):
    n, span, phase, start = map(int,(n,span,phase,start))
    times = np.arange(0,601,2)
    rho, shifted = propagate(n,span,phase,start,times,detector=True)
    ref = reference(phase,start,times)
    p = population(rho)
    standard = population(ref)
    if np.linalg.eigvalsh(rho).min() < -2e-12 or np.linalg.eigvalsh(shifted).min() < -2e-12:
        raise ValueError("Density must be positive")
    worst = float(abs(purity(p)-purity(population(dephase(rho)))).max())
    twirl = rho.copy()
    twirl[:,2,:2] = twirl[:,:2,2] = 0.
    # A common phase twirl annihilates inter-sector coherences, preserving P.
    controls = []
    if start==1:
        with Path(registers.__file__).with_name("figure2.csv").open() as stream:
            for row in csv.DictReader(stream):
                if int(row["phase"]) != phase:
                    continue
                i = int(row["time_ns"])//2
                d = [float(a[i,2]-a[i,1]) for a in (p,standard)]
                controls.append(dict(ns=int(times[i]), contrast=d, observed=float(row["contrast"]),
                                     residuals=[v-float(row["contrast"]) for v in d],
                                     graphic=[float(row[k]) for k in ("graphic_low","graphic_high")]))
    samples = {}
    for ns in (50,100,150,200,250,300,550):
        i = ns//2
        samples[str(ns)] = dict(p=p[i].tolist(),purity=purity(p[i]).tolist(),
                                **{k:measurements(r[i]) for k,r in (
                                    ("bare",rho),("supply",shifted),("classical_drive",ref),
                                    ("twirled",twirl),("mixed",dephase(rho)))})
    return dict(max_p_error=float(abs(p-standard).max()), dephased_purity_change=worst,
                max_bare_error=float(abs(rho-ref).max()),max_joint_error=float(abs(shifted-ref).max()),
                max_bare_3=float(abs(rho[:,2,:2]).max()), samples=samples, controls=controls)


def reduce(rows):
    if any(v["dephased_purity_change"] != 0 or (s=="0" and v["max_bare_3"]>1e-13)
           for (_,s,_,_),v in rows.items()):
        raise ValueError("Single-excitation or energy tag violated")
    return dict(samples={f"{s}/{start}":rows["128",s,"1",start]["samples"]
                         for s in ("0","16") for start in ("1","3")},
                controls={p:rows["128","0",p,"1"]["controls"] for p in ("-1","0","1")},
                convergence={"/".join(k):{a:b for a,b in v.items() if a.startswith("max_")}
                             for k,v in sorted(rows.items())})


if __name__ == "__main__":
    main(run,reduce)
