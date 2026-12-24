"""Keep coherent momentum returns across the entire two-leg pulse sequence."""
from itertools import product
import numpy as np
from scipy.interpolate import CubicSpline
from . import fountain as f, common as c

p,T = c.p,f.T
FILES = ("reentry.py","test_reentry.py","reentry.md","fountain.py","coupled.py",
         "../../selection/count.py","../../selection/figure35.json","../../selection/pulse.py")
SHAPES = {"nominal":1.,"short":2**(-.5),"long":2**.5}
PHASE = ("locked","flip","chirp","jitter")
MESH = {"low":(96,8193,.317,32768),"fine":(192,16385,.739,65536)}
PARTS = ["tests",*(f"2_{s}_1000_locked_{m}" for s,m in product(SHAPES,MESH)),
         *("_".join(map(str,v)) for v in product(
          (16,30,60,90),SHAPES,(300,1000,3000),PHASE,MESH))]
WIDTH = np.asarray(f.count.WIDTHS)
BATCH = 32768


def tables(name,steps,count):
    v = np.linspace(-16.,16.,count)
    def pulse(area,t):
        return f.op.propagate(v*.001,np.full_like(v,np.pi*area),t*SHAPES[name],steps)
    x = abs(pulse(1.,300)[1])**2
    table = CubicSpline(v,np.column_stack((x,*pulse(1.,60),*pulse(.5,30))))
    def read(q):
        z = table(q)
        for j in (1,3):
            n = np.sqrt(abs(z[:,j])**2+abs(z[:,j+1])**2)
            z[:,j:j+2] /= n[:,None]
        return z
    return read


def phases(name,J):
    phi = np.ones((4,J),complex)
    if name=="flip":
        phi[1,1::2] = -1.
    elif name=="chirp":
        phi *= np.exp(1j*np.pi*np.arange(4)[:,None]*np.arange(J)**2/(2*J))
    elif name=="jitter":
        phi *= np.exp(2j*np.pi*np.random.default_rng(21654).random((4,J)))
    return phi


def propagate(v,a,b,h,k,d,phi):
    # Vector order follows the measured momentum classes. Factor out free motion.
    J = phi.shape[1]
    om = p.K*.001*v
    z = np.exp(1j*om*d)
    centre = np.exp(1j*om*T)
    end = centre**2
    x = np.zeros((J+1,len(v)),complex)
    x[0],x[1] = h,k
    q = abs(x)**2
    def move(j,u):
        x[j],x[j+1] = a*x[j]-u.conj()*x[j+1],u*x[j]+a.conj()*x[j+1]
        q[j],q[j+1] = stay*q[j]+flip*q[j+1],flip*q[j]+stay*q[j+1]
    stay,flip = abs(a)**2,abs(b)**2
    step = np.ones_like(z)
    for j in range(1,J):
        step *= z
        move(j,b*step*phi[0,j])
    for j in range(J-1,0,-1):
        move(j,b*centre*step.conj()*phi[1,j])
        step *= z.conj()
    move(0,b*centre)
    reset = x[1].copy()
    step = np.ones_like(z)
    # Product down to class one for each possible prefix of the last descent.
    down = np.ones_like(z)
    out = []
    restricted = np.zeros_like(z)
    for j in range(1,J):
        step *= z
        u = b*centre*step*phi[2,j]
        # A returning class below the top stays at its own link on the descent.
        # For a fresh ascent from class one, it also stayed on the way up.
        restricted += down*a*a*reset
        reset *= u
        move(j,u)
        out.append(down*a*x[j])
        down *= -(b*end*step.conj()*phi[3,j]).conj()
    out.append(down*x[J])
    restricted += down*reset
    # Incoherent alternative erases phase at each pulse.
    for j in range(J-1,0,-1):
        q[j] = stay*q[j]+flip*q[j+1]
    return x[0],out,restricted,q[0]+q[1]


def spectra(v,terms,common,weights,J,size):
    # Deposit each class directly on a uniform grid of projected velocities.
    # The transform span leaves room on both sides for the full input distribution.
    bins = np.zeros((size,len(WIDTH)),complex)
    for i,term in enumerate(terms,1):
        x = size/2+v*(size/128*i/J)
        index = x.astype(int)
        frac = x-index
        signal = common*term.conj()
        # The input stream is ordered. Combine equal deposition bins before adding.
        starts = np.r_[0,np.flatnonzero(np.diff(index))+1]
        idx = index[starts]
        left = np.add.reduceat((1-frac)[:,None]*signal[:,None]*weights,starts,axis=0)
        right = np.add.reduceat(frac[:,None]*signal[:,None]*weights,starts,axis=0)
        bins[idx] += left
        bins[idx+1] += right
    return bins


def width(bins,J):
    y = abs(np.fft.fft(bins,axis=0))
    dt = 2*np.pi/128*1.e9/(J*p.K)
    def first(a):
        lower = np.flatnonzero(a<a[0]*np.exp(-.5))
        if not len(lower):
            return None
        k = int(lower[0])
        return float(dt*(k-1+(a[k-1]-a[0]*np.exp(-.5))/(a[k-1]-a[k])))
    return [[first(x[:len(x)//2]),first(np.r_[x[0],x[:len(x)//2:-1]])] for x in y.T]


def run(n,shape,spacing,phase,mesh):
    J = n//2
    steps,knots,origin,size = MESH[mesh]
    omega = p.K*.032*(n*T)/(2*np.pi)
    # The largest momentum difference is J over two halves.
    cells = 2**(int(np.ceil(np.log2(omega)))+(mesh=="fine"))
    interp = tables(shape,steps,knots)
    pat = phases(phase,J)
    bins = np.zeros((size,len(WIDTH)),complex)
    tally = np.zeros((9,len(WIDTH)),complex)
    error = 0.
    for start in range(0,cells,BATCH):
        v = (start+np.arange(BATCH)+origin)*(32/cells)-16
        selector,a,b,h,k = interp(v).T
        w = np.exp(-.5*(v[:,None]/WIDTH)**2)*np.maximum(0.,selector.real[:,None])
        slow,terms,reset,q = propagate(v,a,b,h,k,spacing*1.e-6,pat)
        fast = sum(terms)
        # Recombination sends the two incident amplitudes to complementary ports.
        common = -4*h*k*slow*np.exp(2j*p.K*v*.001*T)
        bins += spectra(v,terms,common,w,J,size)
        full = abs(slow)**2+abs(fast)**2
        error = max(error,float(max(full.max(),q.max())-1))
        intended = abs(b)**(2*(n-1))
        tally += np.stack((np.ones_like(v),abs(b)**2,intended,
                 intended*4*abs(h*k)**2,full,common*fast.conj(),
                 abs(slow)**2+abs(reset)**2,common*reset.conj(),q))@w
    assert error<1.e-7
    check = float(np.max(abs(bins.sum(0)-tally[5])/tally[0].real))
    assert check<1.e-8
    roots = width(bins,J)
    obs = f.OBS[n]
    output = {}
    for i,u in enumerate(WIDTH):
        flux = tally[0,i].real
        def camera(k,l,den):
            number = float(tally[k,i].real/den)
            hit = {str(L):f.count.compare(number*float(np.exp(-(n-2)/L)),obs["count"])
                   for L in (55,75,95)}
            if l is None:
                return dict(number=number,counts=hit)
            contrast = float(abs(tally[l,i])/tally[k,i].real)
            return dict(number=number,counts=hit,contrast=f.count.compare(contrast,obs["contrast"]),
                        angle=float(np.angle(tally[l,i])))
        values = dict(intended=camera(2,3,tally[1,i].real),all=camera(4,5,flux),
                      middle=camera(6,7,flux),dephased=camera(8,None,flux),roots=roots[i])
        if "time" in obs and None not in roots[i]:
            values["time"] = f.count.compare(sum(roots[i])/2,obs["time"])
        output[str(u)] = values
    return dict(cells=cells,orders=n,results=output,excess=error,deposition=check)


def trial(k):
    if k=="tests":
        return c.tests("reentry")
    n,shape,d,record,mesh = k.split("_")
    return run(int(n),shape,int(d),record,mesh)


def reduce(rows):
    test = rows.pop("tests")
    anchors = {shape:rows[f"2_{shape}_1000_locked_fine"] for shape in SHAPES}
    results,flags = {},[]
    for shape,d,pattern in product(SHAPES,(300,1000,3000),PHASE):
        key = f"{shape}_{d}_{pattern}"
        results[key] = {}
        anchor = anchors[shape]
        for u in anchor["results"]:
            high = {n:rows[f"{n}_{key}_fine"]["results"][u] for n in f.ORDERS[1:]}
            low = {n:rows[f"{n}_{key}_low"]["results"][u] for n in f.ORDERS[1:]}
            high[2] = anchor["results"][u]
            low[2] = rows[f"2_{shape}_1000_locked_low"]["results"][u]
            change = max(abs(high[n][k]["number"]-low[n][k]["number"])
                         for n,k in product(high,("all","middle","dephased","intended")))
            spread = max(abs(high[n]["all"]["contrast"]["predicted"]-
                             low[n]["all"]["contrast"]["predicted"]) for n in high)
            if max(change,spread)>.001:
                flags.append(key+"/"+u)
            item = dict(number_change=change,visibility_change=spread,
                        count90=high[90]["all"]["counts"]["75"]["predicted"],
                        contrast90=high[90]["all"]["contrast"]["predicted"])
            for mode in ("all","middle","intended","dephased"):
                group = high
                pulls = [abs(v[mode]["counts"]["75"]["pull"]) for v in group.values()]
                if mode!="dephased":
                    pulls.extend(abs(v[mode]["contrast"]["pull"]) for v in group.values())
                item[mode] = max(pulls)
            item["widths"] = {n:q["time"]["pull"] if "time" in q else None
                              for n,q in high.items() if "time" in f.OBS[n]}
            results[key][u] = item
    return dict(tests=test,flags=flags,observations=f.OBS,control=anchors,summary=results)


if __name__=="__main__":
    c.dispatch("world-reentry",PARTS,FILES,trial,reduce)
