"""An integer enclosure of the slow/fast decision, including misplacement."""
from pathlib import Path
import json
from . import isolation_bounds as calc
from .alignment import pi_bounds
from ..reflector.batch import run, tests

HERE = Path(__file__).parent
FILES = [HERE/name for name in ("alignment.py","isolation_bounds.py",
         "test_isolation_margin.py","isolation-margin-protocol.md",
         "isolation-margin-push.json","observer-isolation.json",
         "observer-isolation-bounds.json")]
U = calc.SCALE
PI = tuple(int(p*U) for p in pi_bounds())
PARTS = ["tests"]+[f"{k}-{n}" for k in (1,3) for n in range(18)]
LEVELS = [(16,1),(64,1),(256,2),(1024,8),(4096,32)]


def up(a,b):
    return -(-a//b)


def rotation(k,d,count):
    """Enclose P(i*2*d/count), with d and all returned endpoints scaled by U.

    P(u)=k*(x-sin x)/4, x=pi*u. Bound each Taylor term outwards and
    truncate the alternating sum after the positive 23rd and negative
    25th powers. From x^3 on, the terms decrease throughout [0,pi].
    """
    if not 0 <= 2*d <= U or k not in (1,3) or count<1:
        raise ValueError("outside the monotone edge")
    values = []
    for i in range(count+1):
        xl = 2*d*i*PI[0]//(count*U)
        xh = up(2*d*i*PI[1],count*U)
        l,h = xl,xh
        a,b = 0,0
        for j in range(1,13):
            den = U**2*(2*j)*(2*j+1)
            l,h = l*xl*xl//den, up(h*xh*xh,den)
            if j%2:
                a += l
                b += h
            else:
                a -= h
                if j<12:
                    b -= l
        values.append((max(0,k*a//4),up(k*b,4)))
    return values


def window(k,dlo,dhi,count):
    """Return rigorous outer bounds on action over the displacement interval."""
    if dlo>dhi or dhi>U//2:
        raise ValueError("uncovered geometry")
    if dhi<=0:
        return 0,0
    left = rotation(k,max(0,dlo),count)
    right = rotation(k,dhi,count)
    if right[-1][1]>12*U//5:
        raise ArithmeticError("sine sign not covered")
    low = high = 0
    for i in range(count):
        # The positive pulse area in a fixed *fraction* of the overlap
        # increases with its total length. Subtract endpoints at the SAME length.
        ml = max(0,left[i+1][0]-left[i][1])
        mh = right[i+1][1]-right[i][0]
        # S >= 1-P^2/2, by the unit-norm bound on the two initially empty modes.
        sl = U-up(right[i+1][1]**2,2*U)
        ql,qh = left[count-i-1][0],right[count-i][1]
        # q-q^3/6 is concave, so its minimum is attained at one endpoint.
        wl = max(0,min(q-up(q**3,6*U**2) for q in (ql,qh)))
        wh = min(U,qh)
        low += (ml*sl*wl if sl>=0 else mh*sl*wh)//(U**2)
        high += up(mh*wh,U)
    # high bounds the absolute amplitude, low bounds the signed one.
    return 2*max(0,low)**2//U, up(2*high**2,U)


def classify(k,low,high):
    if 8*k*k*low>3*U:
        return "move"
    if 8*k*k*high<3*U:
        return "still"
    return "open"


def certificate(k,n):
    a,b = calc.box(n,30)
    l,r = a[0]-U//1000,b[1]+U//1000
    levels = []
    for cells,pieces in LEVELS:
        bounds = [window(k, l+(r-l)*i//pieces, l+(r-l)*(i+1)//pieces, cells)
                  for i in range(pieces)]
        lo = min(z[0] for z in bounds)
        hi = max(z[1] for z in bounds)
        decision = classify(k,lo,hi)
        levels.append(dict(cells=cells,pieces=pieces,lower=lo,upper=hi,decision=decision))
        if decision!="open":
            break
    return dict(displacement=[l,r],scale=U,levels=levels)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_isolation_margin")
    k,n = map(int,part.split("-"))
    z = certificate(k,n)
    outcome = z["levels"][-1]
    expected = "move" if k==3 and n==0 else "still"
    flags = [] if outcome["decision"]==expected else [outcome["decision"]]
    history = json.loads((HERE/"observer-isolation.json").read_bytes())["results"]
    reduced = json.loads((HERE/"observer-isolation-bounds.json").read_bytes())["results"]
    checks = []
    for key, row in history.items():
        if key=="tests":
            continue
        label,speed,_,_,mode = row["preparation"]
        if (label,speed,mode)!=(n,k,"nominal"):
            continue
        target = row["levels"][-1]["target"]
        if abs(target-(1./k if expected=="move" else 0.))>=1.e-5:
            flags.append("physical target "+key)
        checks.append((key,row["levels"][-1]["collector"],1.e-5))
        if row["ode"] is not None:
            checks.append((key+" direct",row["ode"]["collector"],1.e-7))
    checks.append(("reduced",reduced[f"read-{k}-{n}"]["action"],1.e-12))
    for key,x,tol in checks:
        if not outcome["lower"]/U-tol<=x<=outcome["upper"]/U+tol:
            flags.append("collector "+key)
    return dict(**z,checked=len(checks),flags=flags)


def review(rows):
    groups = {}
    for k in (1,3):
        data = [rows[f"{k}-{n}"]["levels"][-1] for n in range(18)]
        groups[str(k)] = dict(moving=[i for i,z in enumerate(data) if z["decision"]=="move"],
                              open=[i for i,z in enumerate(data) if z["decision"]=="open"],
                              zero_lower=data[0]["lower"],zero_upper=data[0]["upper"],
                              other_upper=max(z["upper"] for z in data[1:]),
                              max_cells=max(z["cells"] for z in data))
    return dict(groups=groups,scale=U,checks=sum(rows[p]["checked"] for p in PARTS[1:]),
                earlier_open=sum(len(rows[p]["levels"])-1 for p in PARTS[1:]),
                flags=[] if not any(rows[p]["flags"] for p in PARTS) else ["inspect"])


if __name__=="__main__":
    run("observer-isolation-margin",PARTS,FILES,evaluate,review)
