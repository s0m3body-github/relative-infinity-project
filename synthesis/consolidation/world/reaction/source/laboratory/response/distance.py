"""Directional response of the finite tungsten experiment to a shared radial law."""
from itertools import product
from pathlib import Path
import json
import sys
import unittest

import numpy as np
from scipy.optimize import brentq,linprog
from scipy.sparse import eye,hstack,vstack,csr_matrix
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from .. import closer
from ..potential import phase as p, records

HERE = Path(__file__).parent
FILES = ("protocol.md","test_distance.py","distance.py")
SOURCES = closer.SOURCES|{"response/"+k:sha(HERE/k) for k in FILES}
H = sorted({q.height for q in p.readings()})
MODES = ("corrected","incoming","coast","fixed")
GRIDS = {"lo":(64,2),"hi":(128,4)}
SPECIAL = ("tests","standard","timing","clock","baseline","phase")
GRID = dict(part=[*SPECIAL,*(f"{mode}_{i}_{j}_{res}" for mode,i,j,res in
                              product(MODES,range(6),range(3),GRIDS))])
B = np.arange(1025)/1000


def cumulative(z,w,edges):
    delta = p.OUTER**2-p.INNER**2
    def loss(radius):
        x = np.hypot(radius,z)
        idx = x.argsort()
        x,m = x[idx],w[idx]
        n = np.searchsorted(x,edges)
        def acc(v):
            return np.r_[0.,v.cumsum()][n]
        return edges*acc(m)-2*acc(m*x)+acc(m*x*x)/np.where(edges>0,edges,1.)
    return (loss(p.INNER)-loss(p.OUTER))/delta


def settings(mode,h):
    delay = p.APEX_DELAY
    base = .38*110*p.RECOIL if mode=="coast" else .24
    speed = p.INCOMING_DRIFT if mode=="incoming" else p.BRAGG_DRIFT
    if mode=="fixed":
        def start(d):
            v = 26*p.RECOIL
            return v*(p.T-d)+v*v/(2*p.GRAVITY)+p.GRAVITY*(p.T+d)**2/2
        origin = start(delay)
        delay = brentq(lambda d:start(d)-origin-h,.05,.22)
    return delay,base,speed


def tallies(mode,i,j,res,edges=B,absolute=False):
    panels,vertical = GRIDS[res] if isinstance(res,str) else res
    params = settings(mode,H[i])
    w,s,m,sep = np.array(list(p.time_samples(H[i],panels,*params))).T
    centre = m+(0,1,-1)[j]*s
    scale = (1,13,13)[j]
    a,b = centre+s/scale,centre-s/scale
    z = np.stack((a,b,a-sep,b-sep))
    w = np.outer([1.,-1.,-1.,1.],w)*(-scale*p.RECOIL_MASS*p.G*p.MASS/p.HBAR)
    points,weights = np.array(p.gauss4(-p.HEIGHT/2,p.HEIGHT/2,vertical)).T
    z = (z[:,:,None]-points).ravel()
    w = (w[:,:,None]*weights/p.HEIGHT).ravel()
    if absolute:
        w = abs(w)
    total = w@(2/(np.hypot(p.INNER,z)+np.hypot(p.OUTER,z)))
    return dict(newton=float(total),prefix=cumulative(z,w,edges).tolist(),params=list(params))


def solve(a,lo,hi,kind):
    # All rows are upper and lower bounds on the shift relative to Newton.
    z = np.vstack((a,-a))
    y = np.r_[hi,-lo]
    n = a.shape[1]
    if kind in ("soft","extra"):
        sign = -1 if kind=="soft" else 1
        g = sign*z.cumsum(axis=1)
        if sign<0:
            g,y = np.vstack((g,np.ones(n))),np.r_[y,1.]
        ans = linprog(np.ones(n),A_ub=g,b_ub=y,bounds=(0,None),method="highs")
        if ans.success:
            change = sign*ans.x[::-1].cumsum()[::-1]
    else:
        unit = eye(n)
        limit = csr_matrix(-np.ones((n,1)))
        g = vstack((hstack((csr_matrix(z),csr_matrix((len(y),1)))),
                    hstack((unit,limit)),hstack((-unit,limit))))
        limits = [(None if kind=="signed" else -1,0 if kind=="weaker" else None)]*n+[(0,None)]
        ans = linprog(np.r_[np.zeros(n),1.],A_ub=g,b_ub=np.r_[y,np.zeros(2*n)],
                      bounds=limits,method="highs")
        if ans.success:
            change = ans.x[:-1]
    if not ans.success:
        assert ans.status==2,ans.message
        return dict(ok=False)
    shift = a@change
    error = float(max(0.,max(shift-hi),max(lo-shift)))
    assert error<1.e-6
    return dict(ok=True,size=float(max(abs(change))),shift=shift.tolist(),q=(1+change).tolist(),error=error)


def score(row,history):
    val = history-row["observed"]
    return val/np.hypot(row["se"],row["local_position_se"])


def run(k):
    if k in ("tests","phase"):
        names = (__package__+".test_distance",) if k=="tests" else (
            "simulator.test_bragg_exchange","simulator.test_phase_memory",
            "simulator.test_neighborhood_measurements.ThreeCloudTests")
        a = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromNames(names))
        return dict(tests=a.testsRun,ok=a.wasSuccessful())
    if k in SPECIAL:
        return closer.run(k)
    mode,i,j,res = k.split("_")
    return tallies(mode,int(i),int(j),res)


def matrix(items,mode,res):
    groups = []
    for i in range(6):
        keys = [items[f"{mode}_{i}_{j}_{res}"] for j in range(3)]
        rows = np.array([[x["newton"],*x["prefix"]] for x in keys])
        groups.extend([*rows,rows[0]-(rows[1]+rows[2])/2])
    return np.array(groups)


def evaluate(rows,block):
    y,s,loc,ref = [np.array([row[k] for row in rows]) for k in
                   ("observed","se","local_position_se","reference")]
    sd = np.hypot(s,loc)
    ref_sd = np.hypot(s,[row["reference_position_se"] for row in rows])
    z = (ref-y)/ref_sd
    mask = abs(z)<=2
    nominal,prefix = block[:,0],block[:,1:]
    def ids(test):
        return np.flatnonzero(test).tolist()
    report = dict(phase=nominal.tolist(),residual=(nominal-y).tolist(),pull=((nominal-y)/sd).tolist(),
                  reference=z.tolist(),required=ids(mask),miss=ids(abs(nominal-y)>2*sd),
                  mismatch=ids(mask&(abs(nominal-y)>2*sd)))
    one = nominal[:,None]-prefix
    fit = abs(one-y[:,None])<=2*sd[:,None]
    report["one_shell"] = dict(priority=ids(fit[mask].all(axis=0)),all=ids(fit.all(axis=0)),
                                first_loss=[next(iter(ids(~q)),None) for q in fit])
    for name,pick,err in (("primary",mask,sd),("all",np.ones(len(z),bool),sd),
                          ("strict",mask,s),("upper",np.arange(len(z))==21,sd)):
        constraints = {}
        lo,hi = y-nominal-2*err,y-nominal+2*err
        for step in (8,4,2,1):
            a = np.diff(prefix[:,::step],axis=1)
            outcomes = {}
            for family in ("free","weaker","soft","extra","signed"):
                q = solve(a[pick],lo[pick],hi[pick],family)
                if q["ok"]:
                    values = nominal+a@(np.array(q["q"])-1)
                    q.update(miss=ids(abs(values-y)>2*err+1.e-6),phase=values.tolist(),
                             pull=((values-y)/err).tolist())
                    del q["shift"]
                    if step!=1:
                        q = dict(ok=True,size=q["size"])
                outcomes[family] = q
            constraints[str(step)] = outcomes
        report[name] = constraints
    return report


def compare():
    data,digests = collect("world-distance-run",GRID,lambda q:q["sources"]==SOURCES)
    items = {k:v["row"] for (k,),v in data.items()}
    checks = {k:items[k] for k in ("tests","timing","clock","phase")}
    flags = [k for k,q in checks.items() if not q["ok"]]
    standard = items["standard"]
    rows = standard["nominal"]
    assert len(rows)==24 and len(standard["runs"])==9
    results = {}
    for mode in MODES:
        base,fine = [matrix(items,mode,r) for r in GRIDS]
        report = evaluate(rows,fine)
        report.update(refine_phase=float(max(abs(fine[:,0]-base[:,0]))),
                      refine_prefix=float(np.max(abs(fine[:,1:]-base[:,1:]))),
                      delays=[items[f"{mode}_{i}_0_hi"]["params"] for i in range(6)])
        if report["refine_phase"]>1.e-6 or report["refine_prefix"]>.0005:
            flags.append(mode+"/grid")
        if mode in MODES[:2]:
            target = standard["nominal" if mode=="corrected" else "drift"]
            report["replay"] = float(max(abs(fine[:,0]-np.array([r["local"] for r in target]))))
            if report["replay"]>1.e-6:
                flags.append(mode+"/replay")
        results[mode] = report
    return dict(sources=SOURCES,inputs=digests,flags=flags,tests=checks,
                standard=standard,original=items["baseline"],results=results)


if __name__=="__main__":
    if len(sys.argv)>1:
        k = sys.argv[1]
        z = run(k)
        evidence("reading",dict(parameters=dict(part=k),sources=SOURCES,row=z))
        verdict("gap" if not z.get("ok",True) else "diagnostic")
    else:
        z = compare()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
