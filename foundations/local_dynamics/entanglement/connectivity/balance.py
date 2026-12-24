"""Numerical outer bounds and attainable scores for arbitrary monotone work tables."""
from collections import defaultdict
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from rip_queue.parallel_reductions import parents
from ..batch import main


def rows(level,mode):
    if mode=="doubling":
        return [(x,x) for x in range(1,level//2+1)]
    if mode=="adjacent":
        return [(x,1) for x in range(1,level)]
    return [(x,y) for x in range(1,level) for y in range(1,min(level-x,x)+1)]


def constraints(level,mode,eps):
    # Even, monotone work with f(0)=0. One equal splitter at the other wing.
    ri,ci,values = [],[],[]
    count = 0
    def add(terms):
        nonlocal count
        combined = defaultdict(float)
        for i,k in terms:
            combined[i] += k
        for i,k in combined.items():
            ri.append(count)
            ci.append(i)
            values.append(k)
        count += 1
    for i in range(level):
        add([(i,1),(i+1,-1)])
    for a,b in rows(level,mode):
        for direction in (1,-1):
            mul = -2*(direction+eps)
            add([(a+b,direction),(a-b,direction),(a,mul),(b,mul)])
    return coo_matrix((values,(ri,ci)),shape=(count,level+1)).tocsr()


def joint_score(w,pairs):
    """A detector with zero total work has no conditional probabilities."""
    if any(w[i]+w[j] <= 0 for i,j in pairs):
        return None
    return float(2*sum((w[i]-w[j])/(w[i]+w[j]) for i,j in pairs))


def run(mode,level,tolerance):
    m,eps = int(level),float(tolerance)
    mat = constraints(m,mode,eps)
    # A at 0 and pi/2. B at opposite angles with half-angle rotor (5,±2).
    # In integer amplitude units the unscaled counts are evaluated at
    # (5d,2d) and (7d,3d). Treat amplitudes at each control as projective.
    d = m//7
    pairs = [(5*d,2*d),(7*d,3*d)]
    extrema = []
    for x,y in pairs:
        eq = np.zeros(m+1)
        eq[[x,y]] = 1
        target = np.zeros(m+1)
        target[x],target[y] = 1,-1
        limits = []
        for sign in (1,-1):
            sol = linprog(sign*target,A_ub=mat,b_ub=np.zeros(mat.shape[0]),
                          A_eq=eq[None,:],b_eq=[1.],bounds=[(0,0)]+[(0,None)]*m,
                          method="highs",options={"primal_feasibility_tolerance":1e-9,
                                                  "dual_feasibility_tolerance":1e-9})
            if not sol.success:
                raise ValueError(sol.message)
            w = sol.x
            residual = float(max(0,(mat@w).max(),abs(eq@w-1),-w.min()))
            if residual>1e-7:
                raise ValueError("Infeasible witness")
            joint = joint_score(w,pairs)
            silent = [[i,j] for i,j in pairs if w[i]+w[j] <= 0]
            limits.append(dict(value=float(target@w),score=joint,silent=silent,
                               weights=(w/w[-1]).tolist(),residual=residual))
        extrema.append(limits)
    scores = [p["score"] for r in extrema for p in r if p["score"] is not None]+[82/29]
    if mode=="doubling" and m==7:
        # Level 7 never occurs in a doubling constraint. Supply a finite table
        # attaining BOTH lower limits, even if the LP chose unrelated optima.
        a = 4*(1-eps)
        lower = [0,1,a,a,a*a,a*a,a*a,a*a]
        if (mat@lower).max() > 1e-7:
            raise ValueError("Invalid lower witness")
        scores.append(joint_score(lower,pairs))
    # The extrema of different ratios can occur for different functions.
    # Do not present their sum as an attained Bell score.
    result = dict(extrema=extrema,outer=[2*sum(r[i]["value"] for r in extrema)
                                      for i in (0,1)],witness=[min(scores),max(scores)],
                constraints=mat.shape[0],violation=max(r["residual"] for v in extrema for r in v))
    if mode=="doubling" and m==7:
        result.update(lower_weights=lower,upper_attained=False)
    return result


def reduce(data):
    for (mode,n,eps),row in data.items():
        lo,hi = row["outer"]
        if lo>82/29+1e-6 or hi<82/29-1e-6:
            raise ValueError("Quadratic solution excluded by numerical solver")
        if eps=="0" and mode!="doubling" and hi-lo>1e-6:
            raise ValueError("Recurrence disagreement")
        if mode=="doubling" and n=="7":
            a,b = 4*(1-float(eps)),4*(1+float(eps))
            if (abs(lo-4*(a-1)/(a+1))>1e-6 or abs(hi-4*b*b/(b*b+1))>1e-6
                    or abs(row["witness"][0]-lo)>1e-6 or row["witness"][1]>=hi
                    or row["upper_attained"] is not False):
                raise ValueError("Seventh level boundary disagrees with analytic limits")
    return dict(ranges={"/".join(k):{a:v[a] for a in ("outer","witness","violation")}
                        for k,v in sorted(data.items())},
                example=data["doubling","14","0"],
                open_boundary={e:r for (m,n,e),r in data.items() if m=="doubling" and n=="7"})


def balance_parents(name):
    """Only the six silent-setting replacements can cross the original revision."""
    root = Path(__file__).parent
    fixes = {r["id"]:r for r in json.loads((root/"interim.json").read_text())
             if r["recipe"]==name}
    files = list(Path("/parents").glob("*.json"))
    if not any(path.stem in fixes for path in files):
        return parents(name)
    original, = (s for s in json.loads((root/"jobs.json").read_text())["studies"]
                 if s["study"]==name)
    def boundary(p):
        return p["mode"]=="doubling" and p["level"]=="7"
    if len(fixes)!=6 or not fixes.keys() <= {p.stem for p in files}:
        raise ValueError("Incomplete seven-level replacement set")
    for path in files:
        run = json.loads(path.read_bytes())["run"]
        fix = fixes.get(path.stem)
        if fix:
            if not boundary(run["parameters"]) or run["parameters"]!=fix["parameters"]:
                raise ValueError("Changed boundary controls")
        elif boundary(run["parameters"]):
            raise ValueError("Unexpected seven-level parent")
        if run["revision"]!=(fix or original)["revision"]:
            raise ValueError("Unpinned balance revision")
    return parents(name,revision_group=boundary)


if __name__=="__main__":
    main(run,reduce,load_parents=balance_parents)
