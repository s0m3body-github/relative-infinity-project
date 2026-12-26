"""Reduce a stationary pole by connected components without using its eigenvectors."""
import json
from pathlib import Path
import numpy as np

PARENT = (Path(__file__).resolve().parents[3]/
          "quantum/electron_current/radiation/moving/transport/stress/clock/collective")
KINDS = ("local","internal")


def groups(n, variant):
    if variant in ("locked","unequal","frozen"):
        return [list(range(n+4))]
    if variant=="pin":
        return []
    if variant=="cut":
        return [[0],[1,3],[2,4]] if n==1 else [[0],list(range(1,n+4))]
    raise ValueError(variant)


def distances(v):
    mat = v@v.T
    gap = np.linalg.norm(v[:,None,:]-v[None,:,:], axis=-1)
    return dict(diagonal=float(abs(mat.diagonal()-1).max()),
                worst=float(abs(mat-1).max()),distance=float(gap.max()),
                gram_identity=float(abs(gap**2 - (mat.diagonal()[:,None]
                                   +mat.diagonal()[None,:]-2*mat)).max()))


def solve(a):
    x,_,rank,s = np.linalg.lstsq(a,np.ones(len(a)),rcond=None)
    if rank!=2:
        raise ValueError("Mass and binding responses are not separately identifiable")
    return dict(coefficients=x.tolist(),singular=s.tolist(),residual=float(abs(a@x-1).max()))


def trial(n,kind):
    src = json.loads((PARENT/"internal.json").read_text())["results"]
    arch = json.loads((PARENT/"medium.json").read_text())["results"]
    flags, grids, graphs, charges = [], {}, {}, {}
    for grid in ("fine","wide"):
        sample = src[f"{'rest' if kind=='internal' else 'local'}-{n}-{grid}"]
        if sample["flags"]:
            raise ValueError("Failed source preparation")
        m = np.array(sample["masses"])
        q = np.array(sample["charges"])/m[:,None]
        if q.shape!=(2*n,n+4) or np.any(m<=0):
            raise ValueError("Incomplete material table")
        charges[grid] = q
        a = np.column_stack((q[:,:-2].sum(axis=1),q[:,-2:].sum(axis=1)))
        fit = solve(a)
        grids[grid] = dict(fit,normalized=a.tolist())
        if (min(fit["singular"])<=1e-7 or max(abs(z-1) for z in fit["coefficients"])>=1e-4
                or fit["residual"]>=1e-6):
            flags.append(grid)
    q = charges["fine"]
    for variant in ("locked","unequal","cut","pin","frozen"):
        p = q.copy()
        if variant=="frozen":
            p[:,-2:] = 0.
        clusters = groups(n,variant)
        v = np.empty((len(q),len(clusters)))
        for j,g in enumerate(clusters):
            v[:,j] = np.sqrt((n+4)/len(g))*p[:,g].sum(axis=1)
        prior = arch[f"{kind}-{n}-{variant}"]
        error = float(abs(v@v.T-prior["residue"]).max())
        row = dict(distances(v),matrix_error=error,components=len(clusters))
        graphs[variant] = row
        if prior["flags"] or len(clusters)!=prior["nullity"] or error>=1e-8:
            flags.append(variant)
        if variant in ("locked","unequal"):
            if row["worst"]>=1e-6:
                flags.append("missing common pole")
        elif row["worst"]<=.01:
            flags.append("lost adverse control")
    # Use the entire extra right singular subspace, without guessing numerical rank.
    nullspace = np.linalg.svd(q,full_matrices=True)[2][len(q):].T
    residual = {grid:float(np.linalg.norm(a@nullspace,ord=2)) for grid,a in charges.items()}
    return dict(kind=kind,n=n,graphs=graphs,grids=grids,flags=flags,
                unconstrained=n+4-2*n,null_projection=residual)


if __name__=="__main__":
    print(json.dumps([trial(n,k) for k in KINDS for n in (1,2,3)],indent=2))
