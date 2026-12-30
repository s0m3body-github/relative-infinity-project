"""Can any nonnegative cubic link rule cancel its second-order lag with a stable time step?

For S(k) = sum_d w_d (1 - cos k.d) with w_d >= 0 and sum_d w_d (k.d)^2 = 2 k^2, the
direction-averaged frequency is k (1 - M4 k^2/240 + k^2/(24 a^2)) with M4 = sum_d w_d |d|^4
and the explicit recurrence 2 cos(w/a) = 2 - S/a^2. Stability needs 4 a^2 >= max S.
A stable cancelling step exists exactly when F = M4 max S <= 40. Since every |d| >= 1,
M4 >= 6, so continuous time always lags with coefficient at most -1/40.
"""
from itertools import permutations,product
import json
from math import pi
import sys
import numpy as np
from scipy.optimize import linprog
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import modes as m

HERE = m.w.HERE
NAME = "world-pitch-positive-run"
RECIPE = HERE.parents[5]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"positive.py":sha(HERE/"positive.py")}
COARSE,FINE,SCAN = 28,96,80
THRESHOLD = 40.


def orbits(reach):
    seen,out = set(),[]
    for d in product(range(-reach,reach+1),repeat=3):
        key = tuple(sorted(map(abs,d),reverse=True))
        if any(d) and key not in seen:
            seen.add(key)
            out.append(np.array(sorted({tuple(s*c for s,c in zip(signs,perm))
                                        for perm in permutations(key)
                                        for signs in product((-1,1),repeat=3)})))
    return out


def zone(count,wedge):
    g = pi*np.arange(count+1)/count
    k = np.stack(np.meshgrid(g,g,g,indexing="ij"),axis=-1).reshape(-1,3)
    return k[(k[:,0]>=k[:,1])&(k[:,1]>=k[:,2])] if wedge else k


def table(shells,k):
    """S of each unit-weight orbit at every wave vector."""
    return np.stack([(1-np.cos(k@d.T)).sum(axis=1) for d in shells],axis=1)


def solve(part):
    reach,kind = part.split("-")
    shells = orbits(int(reach))
    second = np.array([(d**2).sum() for d in shells],float)       # sum |d|^2 = 6 normalises the speed
    fourth = np.array([((d**2).sum(axis=1)**2).sum() for d in shells],float)
    cubic = np.array([(d[:,0]**4).sum()-3*(d[:,0]**2*d[:,1]**2).sum() for d in shells],float)
    A,fine = table(shells,zone(COARSE,True)),table(shells,zone(FINE,True))
    n = len(shells)
    lo,hi = 6*min(fourth/second),6*max(fourth/second)
    rows,best = [],None
    for j in range(SCAN):
        target = float(lo*(hi/lo)**(j/(SCAN-1)))
        eq = [np.append(second,0.),np.append(fourth,0.)]
        rhs = [6.,target]
        if kind=="isotropic":
            eq.append(np.append(cubic,0.))
            rhs.append(0.)
        r = linprog(np.append(np.zeros(n),1.),A_ub=np.hstack((A,-np.ones((len(A),1)))),b_ub=np.zeros(len(A)),
                    A_eq=np.array(eq),b_eq=rhs,bounds=[(0,None)]*(n+1),method="highs")
        if r.status!=0:
            rows.append([target,None,None])
            continue
        w = np.clip(r.x[:n],0.,None)
        top = float((fine@w).max())
        rows.append([target,float(r.x[n]),top*target])
        if best is None or top*target<best["F"]:
            best = dict(F=float(top*target),M4=target,largest_symbol=top,coarse_symbol=float(r.x[n]),
                        weights={",".join(map(str,d[-1])):float(x) for d,x in zip(shells,w) if x>1.e-12},
                        links=int(sum(len(d) for d,x in zip(shells,w) if x>1.e-12)))
    if best:
        a2 = best["largest_symbol"]/4
        best["largest_stable_step_per_pitch"] = 1/a2**.5
        best["continuous_lag"] = -best["M4"]/240
        best["lag_at_largest_stable_step"] = -best["M4"]/240+1/(24*a2)
        best["cancels"] = bool(best["F"]<=THRESHOLD)
    # Control: the six nearest links alone give M4 = 6, max S = 12 and F = 72.
    six = [i for i,d in enumerate(shells) if (d**2).sum(axis=1)[0]==1]
    w = np.zeros(n)
    w[six] = 1.
    control = float((fine@w).max()*fourth@w)
    return dict(reach=int(reach),kind=kind,orbits=n,points=[len(A),len(fine)],scan=rows,best=best,
                control_six_links=control,control_ok=bool(abs(control-72)<1.e-9),threshold=THRESHOLD)


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    flags = [p for p,z in rows.items() if not z["control_ok"] or not z["best"]]
    found = [p for p,z in rows.items() if z["best"] and z["best"]["cancels"]]
    return dict(sources=SOURCES,inputs=ids,flags=flags,counterexamples=found,
                smallest={p:z["best"] and z["best"]["F"] for p,z in rows.items()},
                rows={p:{k:v for k,v in z.items() if k!="scan"} for p,z in rows.items()},
                statement="No stable cancelling step exists for a positive rule when every F exceeds 40. "
                          "The zone maximum is sampled on a 96-point wedge, so a value just above 40 is not a proof.")


if __name__=="__main__":
    if len(sys.argv)>1:
        z = solve(sys.argv[1])
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=z))
        verdict("diagnostic" if z["control_ok"] else "gap")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
