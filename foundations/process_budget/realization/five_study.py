"""Conic proposals in a whitened basis. Use original complex Gram coordinates to verify."""
from itertools import product
import numpy as np
from . import five as f
from synthesis.consolidation.world.relational.reflector.batch import run, tests

PARTS = ["tests"]+[m+"-"+s for m,s in product(("60","90","both"),("1","2"))]
FILES = [*(f.c.HERE/p for p in ("five-protocol.md","test_five.py","five.py","propagation.json",
                                  "five.json","test_transfer.py","certificate.py","counting.py","transfer.py")),
         "rip_queue/recipes/phase-five-run.json","rip_queue/recipes/phase-five-score.json",
         "rip_queue/studies/phase-five.json"]


def propose(n,r,mode):
    from cvxopt import solvers, matrix
    solvers.options.update(show_progress=False, maxiters=120, abstol=1e-9, reltol=1e-9,
                           feastol=1e-9, refinement=2)
    x = np.linalg.cholesky(np.array(f.gram(n),complex)).conj().T
    basis = np.array([f.unpack(v,1) for v in np.eye(25,dtype=int).tolist()],complex)
    reads = np.array([(x.conj().T@b@x).diagonal().real for b in basis]).T
    out = np.hstack([np.kron(reads,np.array([a]).T/r) for a in f.F])
    y = np.array(f.targets(mode),float)
    gl = np.c_[np.vstack([out,-out]), -np.ones(40)]
    hl = np.r_[y.min(axis=0),-y.max(axis=0)]
    # Real block embedding for each Hermitian cone.
    cols = np.array([np.block([[b.real,-b.imag],[b.imag,b.real]]).flatten("F") for b in basis]).T
    blocks = []
    for a in f.I:
        z = np.zeros((100,126))
        z[:,25*a:25*a+25] = cols
        blocks.append(z)
    ans = solvers.sdp(matrix(np.r_[np.zeros(125),1.]),matrix(gl),matrix(hl),
                      [matrix(-z) for z in blocks]+[matrix(sum(blocks))],
                      [matrix(np.zeros((10,10))) for _ in f.I]+[matrix(np.eye(10))])
    data = dict(n=n,status=ans["status"],estimate=ans["primal objective"])
    if ans["x"] is None or ans["zs"] is None:
        return data
    # Mix in a little uniform noise for strict positivity after rounding.
    solution = np.array(ans["x"]).ravel()[:-1].reshape(5,25)
    effects = np.einsum("ij,jkl->ikl",solution,basis)
    for w in (1e-5,1e-6,1e-7,1e-4):
        raw = [f.pack(x.conj().T@((1-w)*a+np.eye(5)*w/6)@x) for a in effects]
        try:
            data["upper"] = f.upper(n,r,mode,raw)
            data["raw"] = raw
            return data
        except ArithmeticError:
            pass
    z = np.array(ans["zl"]).ravel()
    d = [round(u*f.SCALE) for u in z[20:]-z[:20]]
    a = np.array(ans["zs"][-1])
    h = a[:5,:5]+a[5:,5:]+1j*(a[5:,:5]-a[:5,5:])
    inv = np.linalg.inv(x)
    for w in (1e-9,1e-8,1e-7,1e-6,1e-5):
        h0 = f.pack(inv@(h+w*np.eye(5))@inv.conj().T)
        try:
            data["lower"] = f.lower(n,r,mode,d,h0)
            data.update(d=d,h=h0)
            return data
        except ArithmeticError:
            pass
    return data


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_five",__package__+".test_transfer")
    mode,side = part.split("-")
    r = int(side)
    history,hi,lo = [],None,None

    def try_count(n):
        v = propose(n,r,mode)
        history.append({k:u for k,u in v.items() if k not in ("raw","h","d")})
        return v

    start = 16 if r==1 else 33
    for n in (start-1,start,64,128):
        v = try_count(n)
        if "upper" in v:
            hi = v
            break
        if "lower" in v:
            lo = v
    if hi and lo:
        while hi["n"]-lo["n"]>1:
            v = try_count((hi["n"]+lo["n"])//2)
            if "upper" in v:
                hi = v
            elif "lower" in v:
                lo = v
            else:
                break
        if hi["n"]==lo["n"]+1:
            return dict(n=hi["n"],raw=hi["raw"],d=lo["d"],h=lo["h"],history=history,flags=[])
    return dict(history=history,hi=hi,lo=lo,flags=["unresolved"])


def review(rows):
    results = {part:f.check(part,rows[part]) for part in PARTS[1:] if not rows[part]["flags"]}
    return dict(proofs=results,tests=rows["tests"]["tests"],flags=[])


if __name__=="__main__":
    run("phase-five",PARTS,FILES,evaluate,review)
