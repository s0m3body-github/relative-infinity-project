"""Receiver outputs before opening the reserved propagation rows."""

import numpy as np
from . import manufacture as m, pointer as p, clock

W = (24,36,48,60)
MODES = ("off","partial","keep","undo")
BITS = (6,8,10,12,14,16,18,20,24)
GAINS = (.98,.99,.999,1.001,1.01,1.02)
TIMES = (240,360,420,480,540,570,600,630,660,720,780,840,960,1200)


def windows(sites,prob,r):
    return [float(sum(w*(1 if abs(x-sign*d)<12 else .5 if abs(x-sign*d)==12 else 0)
                      for x,w in zip(sites,prob,strict=True))) for sign in (1,-1)[:r] for d in W]


def station(chip,signal,r):
    _,x,left = p.outgoing(chip,signal)
    mass = [float(np.sum(abs(x[:,chip.route[-1]==a])**2)) for a in chip.stations]
    return windows(chip.stations,mass,r)


def row(size,r,k):
    chip = m.make(size,r)
    signal = p.prepare(k)
    modes = {t:p.trial(chip,signal,t) for t in MODES}
    ideal = modes["keep"]
    reads = windows(chip.stations,ideal["read"],r)
    margin = clock.timing(chip,600,"keep")
    actual = [q*margin for q in reads]
    cells = clock.path_record(chip,ideal["positions"],600)
    pointer = windows(range(-66,67),cells,r)
    flags = []
    if max(abs(x-y) for x,y in zip(actual,pointer))>1e-10 or abs(sum(cells)-1)>1e-10:
        flags.append("position")
    if ideal["uncaptured"]>1e-20 or abs(modes["undo"]["overlap"]-1)>1e-9:
        flags.append("exchange")
    for mode,t in modes.items():
        w = dict(off=0.,undo=0.,partial=.5,keep=1.)[mode]
        if max(abs(t["norm"]-1),abs(t["overlap"]-t["prediction"]),
               abs(sum(t["retained"])-w))>1e-9:
            flags.append(mode)
    error = {}
    for bits in BITS:
        z,b = m.rounded(chip,bits)
        val = station(z,signal,r)
        dev = max(abs(x-y) for x,y in zip(val,reads))
        if dev>b+1e-10:
            flags.append(f"rounding {bits}")
        error[str(bits)] = dict(read=val,bound=b)
    perturb = {}
    for law,g in [("shift",v) for v in GAINS]+[("boson",1.)]:
        q = p.trial(chip,signal,"keep",law,g)
        if max(abs(q["norm"]-1),abs(q["overlap"]-q["prediction"]))>1e-9:
            flags.append("adverse conservation")
        perturb[law if law=="boson" else str(g)] = dict(
            read=windows(chip.stations,q["read"],r),uncaptured=q["uncaptured"],
            overlap=q["overlap"],blank_color=q["blank_color"])
    return dict(n=chip.n,size=size,sides=r,phase=k,read=actual,position=pointer,
                modes=modes,errors=error,perturb=perturb,flags=flags)


def device(size,r):
    chip = m.make(size,r)
    wait = {str(t):[clock.timing(chip,t,"keep"),clock.timing(chip,t,"undo")] for t in TIMES}
    return dict(n=chip.n,arrival=chip.arrival,at=list(chip.stations),timing=wait,
                outside=clock.outside(600,chip.arrival),flags=[],**chip.audit)


def direct(k,t):
    """Check the gauge transformation on a small but complete path and two active levels."""
    from scipy.sparse import bmat,diags
    from scipy.sparse.linalg import expm_multiply
    # In a two-state sector put noncommuting mixers on the actual clock at first,
    # middle and late links. Construct the physical hopping matrix independently.
    blocks = np.tile(np.eye(2,dtype=complex),(clock.LAST,1,1))
    blocks[11] = np.array([[1,-1],[1,1]])/np.sqrt(2.)
    blocks[36] = [[0,1j],[1j,0]]
    blocks[172] = [[1,0],[0,1j]]
    blocks[515] = [[0,-1],[1,0]]
    n = clock.LAST+1
    hop = bmat([[diags(clock.J*blocks[:,i,j],-1,shape=(n,n)) for j in range(2)]
                for i in range(2)],format="csr")
    h = hop+hop.getH()
    init = np.zeros(2*n,complex)
    init[k*n] = 1.
    z = expm_multiply(-1j*t*h,init,traceA=0.)
    v = np.empty((n,2),complex)
    v[0] = init[::n]
    for j,u in enumerate(blocks):
        v[j+1] = u@v[j]
    expect = (v.T*((-1j)**(clock.L%4)*np.sqrt(clock.weights(t)))).ravel()
    return float(np.linalg.norm(expect-z))
