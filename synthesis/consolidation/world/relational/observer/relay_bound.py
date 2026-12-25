"""An enclosure by sorted exact kicks, independent of the continuous trajectory solvers."""
from pathlib import Path
from .reliability import position, trig
from .isolation_margin import U, rotation, up
from ..reflector.batch import run, tests

HERE = Path(__file__).parent
FILES = [HERE/p for p in ("test_relay_bound.py","reuse-supply-protocol.md",
    "reliability.py","isolation_margin.py","isolation_bounds.py","alignment.py")]
PARTS = ["tests"]+[f"label-{n}" for n in range(18)]


def rotate(x,y,angle):
    """Rounded rotation with a local Euclidean error bounded by the coordinate sum."""
    l,h = angle
    if max(abs(x),abs(y))>2*U or not 0<=l<=h:
        raise ArithmeticError("rotation domain")
    c,C = trig(l,False)
    s,S = trig(l,True)
    # Both functions are 1-Lipschitz. Round each coordinate down on the U grid.
    cost = 4*((C-c)+(S-s)+2*(h-l))+2
    return (c*x-s*y)//U,(s*x+c*y)//U,cost


def enclose(n,cells):
    low,high = position(n,0)
    error = 0
    if high[1]<=0:
        a,b = [0,0],[U,U]
    else:
        if low[0]<=0:
            raise ArithmeticError("overlap endpoint")
        left,right = rotation(3,low[0],cells),rotation(3,high[1],cells)
        def area(i):
            return max(0,left[i+1][0]-left[i][1]),right[i+1][1]-right[i][0]
        x,h,y = U,0,0
        for i in range(cells):
            p,q = area(i),area(cells-1-i)
            x,h,err1 = rotate(x,h,p)
            h,y,err2 = rotate(h,y,q)
            # Sorting infinitesimal rotations in this cell costs at most p*q.
            error += err1+err2+up(p[1]*q[1],U)
        # Finish the isolated source wing by 3pi/2 - P(L).
        # b = -x cos(P(L)) - h sin(P(L)).
        z,_,cost = rotate(x,-h,(left[-1][0],right[-1][1]))
        error += cost
        def interval(v):
            return [max(0,abs(v)-error),min(U,abs(v)+error)]
        a,b = interval(y),interval(z)
    actions = []
    for j in range(16):
        den = U**(2*j+1)
        actions.append([2*a[0]**2*b[0]**(2*j)//den,up(2*a[1]**2*b[1]**(2*j),den)])
    return dict(cells=cells,a=a,b=b,error=error,actions=actions,scale=U)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_relay_bound")
    n = int(part[6:])
    levels = []
    for cells in (64,256,1024,4096,16384,65536):
        r = enclose(n,cells)
        open_cases = [j for j,(lo,hi) in enumerate(r["actions"],1) if 24*lo<=U<=24*hi]
        levels.append(dict(**r,unresolved=open_cases))
        if not open_cases:
            break
    on = [j for j,(lo,hi) in enumerate(r["actions"],1) if 24*lo>U]
    flags = ["unresolved"] if open_cases else []
    if on!=(list(range(1,13)) if n==0 else []):
        flags.append("launches")
    return dict(levels=levels,on=on,flags=flags)


def review(rows):
    z = rows["label-0"]["levels"][-1]
    return dict(last=z["actions"][11],next=z["actions"][12],cells=z["cells"],scale=U,
                earlier=sum(len(r["levels"])-1 for k,r in rows.items() if k!="tests"),
                flags=[p for p in PARTS if rows[p]["flags"]])


if __name__=="__main__":
    run("observer-relay-bound",PARTS,FILES,evaluate,review)
