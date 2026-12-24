"""Conditional molecular parity witnesses with explicit analyzer assumptions."""
import csv
import numpy as np
from scipy.optimize import linprog
from ..motion_phase.molecular_qutrit.phase_scan.scans import parity
from .batch import DATA, main


def rms(x):
    return float(np.mean(x*x)**.5)


def read(panel):
    records = parity(panel)
    held = [r for r in records if r["role"] == "held"]
    old = dict(count=len(held), **{
        k:rms(np.array([r[f+"_minus_observed"] for r in held]))
        for k,f in (("two","prediction"),("sim","standard"))})
    with (DATA / f"3{panel}-left.csv").open(newline="") as stream:
        values = np.array(list(map(float, list(csv.reader(stream))[1][1:]))).reshape(4,4)
    if not np.all((values>=0) & (values<=1)):
        raise ValueError("Invalid population or uncertainty")
    return records,values,old


def population_box(pop,k):
    # Intersect published asymmetric intervals with the probability simplex.
    # The printed e central values are inconsistent, including in the workbook.
    lo = np.maximum(0,pop[:,0]-k*pop[:,3])
    hi = np.minimum(1,pop[:,0]+k*pop[:,2])
    feasible = lo.sum()<=1+1e-9 and hi.sum()>=1-1e-9
    return dict(central_sum=float(pop[:,0].sum()), feasible=bool(feasible),
                lo=lo.tolist(),hi=hi.tolist(),
                even=[float(max(lo[0]+lo[3],1-hi[1]-hi[2])),
                      float(min(hi[0]+hi[3],1-lo[1]-lo[2]))] if feasible else None)


def design(t, first):
    cols = [np.ones(len(t))]
    if first:
        cols.extend((np.cos(t),np.sin(t)))
    return np.column_stack(cols+[np.cos(2*t),np.sin(2*t)])


def analyze(t, y, lo, hi, first, axis=None):
    # For exact harmonic data, u @ pinv(X)[-2:] extracts a unit projection
    # of the second harmonic. Each error interval is propagated in its own sign.
    x = design(t,first)
    if np.linalg.matrix_rank(x) < x.shape[1]:
        raise ValueError("Analyzer angles do not span the harmonics")
    inverse = np.linalg.pinv(x)
    coeff = inverse@y
    c = np.linalg.norm(coeff[-2:])
    if axis is None:
        axis = coeff[-2:]/c if c > 1e-12 else np.array([1.,0.])
    w = axis @ inverse[-2:]
    lower = w@y - np.maximum(w,0)@lo - np.maximum(-w,0)@hi
    # Check existence separately. A contradictory box cannot witness anything.
    ans = linprog(np.r_[np.zeros(x.shape[1]), 1.],
                  A_ub=np.vstack((np.c_[x,-hi], np.c_[-x,-lo])),
                  b_ub=np.r_[y,-y], bounds=[(None,None)]*x.shape[1]+[(0,None)],
                  method="highs", options={"presolve":True})
    if not ans.success:
        raise ValueError(ans.message)
    return dict(contrast=float(c), offset=float(coeff[0]), coeff=coeff.tolist(),
                projection=float(w@y), lower=float(lower), min_expansion=float(ans.fun),
                compatible=bool(ans.fun <= 1+1e-7), leverage=float(abs(w).sum()),
                rms=rms(x@coeff-y))


def select(rows, split):
    return [r for r in rows if split=="all" or r["role"]=="held"]


def run(panel, harmonics, split, width):
    records, pop, old = read(panel)
    ctrl = [r for r in records if r["role"]=="control3"]
    ref = np.linalg.solve(design(np.array([r["phase_rad"] for r in ctrl]),False),
                          [r["observed"] for r in ctrl])[-2:]
    axis = ref/np.linalg.norm(ref)
    sample = select(records, split)
    t,y,lo,hi,sim = np.array([[r[k] for r in sample] for k in
                              ("phase_rad","observed","lower","upper","standard")])
    k = float(width)
    first = harmonics == "mixed"
    result = analyze(t,y,k*lo,k*hi,first,axis)
    # Positivity of the even block is necessary for a common physical state.
    # A *separable* state must also be positive under partial transpose.
    box = population_box(pop,k)
    if panel=="e" and box["feasible"]:
        cap = min(box["even"][1],2*np.sqrt(box["hi"][0]*box["hi"][3]))
        ppt = min(1-box["even"][0],2*np.sqrt(box["hi"][1]*box["hi"][2]))
    else:
        # Odd populations precede a fixed extra local rotation. No substitution
        # of those populations into the even-block formula after that rotation.
        cap, ppt = 1., .5
    limit = min(.5,float(ppt))
    box_ok = box["feasible"] and result["compatible"] and result["lower"] <= cap+1e-8
    drift = (result["lower"]-.5)/result["leverage"]
    # One contrast from three controls in the opposite preparation.
    def basis(p,angle):
        return np.sin(2*angle) if p=="e" else -np.cos(2*angle)
    other = "e" if panel=="f" else "f"
    train = [r for r in parity(other) if r["role"]=="control3"]
    u = basis(other,np.array([r["phase_rad"] for r in train]))
    gain = float(np.clip((u @ [r["observed"] for r in train])/(u@u),0,1))
    v = basis(panel,t)
    residuals = dict(transfer=gain*v-y, separable=min(.5,gain)*v-y, ideal=v-y,
                     no_coherence=-y, sim=sim-y)
    return dict(old=old,n=len(t),populations=pop.tolist(),population_box=box,
                harmonic=result,axis=axis.tolist(),positive_cap=float(cap),
                product_cap=limit,consistent_screen=bool(box_ok),
                conditional_gap=float(result["lower"]-limit) if box_ok else None,
                systematic_to_half=float(drift) if box_ok else None,
                gain_from_other=gain, rms={a:rms(b) for a,b in residuals.items()},
                phase=t.tolist(), signed={a:b.tolist() for a,b in residuals.items()})


def reduce(rows):
    # The same predictions recur across analysis choices, count them once.
    def brief(row):
        h = row["harmonic"]
        return {k:h[k] for k in ("contrast","lower","min_expansion","compatible")} | {
            k:row[k] for k in ("product_cap","conditional_gap","systematic_to_half")}
    return dict(holdout={p:rows[p,"second","held","2"] for p in "ef"},
                checks={"/".join(k):brief(r) for k,r in sorted(rows.items())})


if __name__ == "__main__":
    main(run, reduce)
