"""Integer enclosures for terminal actions. One tick is 10^-18."""
import json
from math import isqrt
from pathlib import Path
from ..reflector.batch import run, tests
from .isolation_bounds import series
from .isolation_margin import U, PI, up, rotation
from .reliability import trig

HERE = Path(__file__).parent
FILES = [HERE/name for name in ("test_writer_bounds.py","writer-protocol.md","writer-push.json",
    "isolation_bounds.py","alignment.py","isolation_margin.py","reliability.py","observer-writer.json")]
DEN = (0,1,2,4,5,8,16)
PARTS = (["tests"]+[f"unit-{q}" for q in DEN]+[f"irr-{i}" for i in range(64)]
         +[f"gain-{i}" for i in range(28)])
ROOT = isqrt(2*U*U)


def phase(n,code):
    # Degrees from the 4-degree axis.
    if code=="irr":
        return 10*n*ROOT-4*U,10*n*(ROOT+1)-4*U
    den = int(code)
    return ((20*n*U//den-4*U,up(20*n*U,den)-4*U) if den else (-4*U,-4*U))


def fold(lo,hi):
    def delta(x):
        return abs((x+180*U)%(360*U)-180*U)
    a,b = sorted((delta(lo),delta(hi)))
    if up(lo,360*U)<=hi//(360*U):
        a = 0
    if up(lo-180*U,360*U)<=(hi-180*U)//(360*U):
        b = 180*U
    return a,b


def flight(angle):
    if not 0<=angle<=180*U:
        raise ValueError("unfolded angle")
    v = min(angle,180*U-angle)
    l,h = v*PI[0]//(180*U),up(v*PI[1],180*U)
    a,b = trig(h,False)[0],trig(l,False)[1]
    if angle>90*U:
        a,b = -b,-a
    terms = [v*p for v in (a,b) for p in PI]
    return series(min(terms)//(4*U))[0],series(up(max(terms),4*U))[1]


def position(lo,hi):
    # D increases with m, which decreases with folded angle.
    return flight(hi)[0],flight(lo)[1]


def action(low,high,cells):
    """Cover all displacements between low and high without a monotonicity assumption."""
    if low>high or high>U//2 or cells<16:
        raise ValueError("ordering or mesh")
    if high<=0:
        return 0,0
    low = max(0,low)
    d = (low+high)//2
    table = rotation(3,d,cells)
    # A skew generator with |p|,|q|<5 and derivatives <8.
    # Error of each degree-two step bounded against exact orthogonal propagation.
    error = up(200*(2*d)**3,cells**2*U**2)
    # On a fractional interval both rates increase with d. Integrated change
    # per channel <= 10 times the displacement change.
    error += 20*max(high-d,d-low)
    x,h,z = U,0,0
    def area(i):
        a,b = table[i],table[i+1]
        return max(0,b[0]-a[1]),b[1]-a[0]
    for i in range(cells):
        p,ph = area(i)
        q,qh = area(cells-1-i)
        if x*x+h*h+z*z>4*U*U or p<0 or ph<p or q<0 or qh<q:
            raise ArithmeticError("norm or rounding bound")
        error += 4*(ph-p+qh-q)+3
        v = p*x-q*z
        u = 2*U*h+v
        x,h,z = (x+(-p*u)//(2*U*U),h+(2*U*v-(p*p+q*q)*h)//(2*U*U),z+(q*u)//(2*U*U))
    return 2*max(0,abs(z)-error)**2//U,up(2*(abs(z)+error)**2,U)


def bit(lo,hi):
    return "1" if 24*lo>U else "0" if 24*hi<U else "?"


def cover(lo,hi,stats):
    if hi<=0:
        return (0,0)
    # The commutator bound from the earlier finite-reader proof also holds
    # for the collector component. pi^6/20 < 49.
    if 2*24*49**2*hi**12<U**12:
        return 0,up(2*49**2*hi**12,U**11)
    for k in range(4,17):
        n = 2**k
        a,b = action(lo,hi,n)
        stats["max_cells"] = max(n,stats["max_cells"])
        if bit(a,b)!="?":
            return a,b
        stats["refinements"] += 1
        # Spatial uncertainty already dominates. Subdivide the interval.
        if (hi-lo)*n*n>20*U:
            break
    return None


def grid(counts,code):
    items = sorted((*position(*fold(*phase(n,code))),n) for n in counts)
    signs = {}
    stats = dict(max_cells=0,refinements=0,groups=0,margin_x24=U)
    def assess(rows):
        if not rows:
            return
        lo,hi = rows[0][0],max(r[1] for r in rows)
        bounds = cover(lo,hi,stats)
        if bounds is None and len(rows)>1:
            j = len(rows)//2
            assess(rows[:j])
            assess(rows[j:])
            return
        label = "?" if bounds is None else bit(*bounds)
        if bounds:
            stats["margin_x24"] = min(stats["margin_x24"],max(24*bounds[0]-U,U-24*bounds[1]))
        stats["groups"] += 1
        for _,_,n in rows:
            signs[n] = label
    assess(items)
    return dict(word="".join(signs[n] for n in counts),stats=stats,
                flags=[n for n in counts if signs[n]=="?"])


def calibration(n):
    x = (20*n-4)*U
    arc = fold(x-n*U//5,x+n*U//5)
    lo,hi = position(*arc)
    stats = dict(max_cells=0,refinements=0)
    # Both extrema are attained. Their uncertainty here is rounding alone.
    ends = [cover(*flight(angle),stats) for angle in arc]
    leaves = []
    if None in ends:
        status = "open"
    elif bit(*ends[0])!=bit(*ends[1]):
        status = "ambiguous"
    else:
        def split(l,r,depth):
            value = cover(l,r,stats)
            if value is not None:
                leaves.append([l,r,*value])
                return bit(*value)
            if depth==24:
                return "open"
            m = (l+r)//2
            a = split(l,m,depth+1)
            if a=="open":
                return a
            b = split(m,r,depth+1)
            return a if a==b else "open"
        status = split(lo,hi,0)
    return dict(n=n,arc=arc,range=[lo,hi],end_actions=ends,stats=stats,pieces=len(leaves),
                upper=max((z[3] for z in leaves),default=None),
                lower=min((z[2] for z in leaves),default=None),status=status)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_writer_bounds")
    mode,i = part.split("-")
    i = int(i)
    if mode=="gain":
        data = [calibration(n) for n in range(4*i,min(109,4*i+4))]
        return dict(data=data,flags=[r["n"] for r in data if r["status"]=="open"])
    if mode=="unit":
        return grid(range(36*i if i else 2),str(i))
    return grid(range(i*128,(i+1)*128+int(i==63)),"irr")


def review(rows):
    source = json.loads((HERE/"observer-writer.json").read_bytes())
    discrepancies = [key for key,v in rows.items()
                     if "word" in v and v["word"]!=source["results"][key]["word"]]
    values = {r["n"]:r["status"] for result in rows.values() for r in result.get("data",[])}
    if sorted(values)!=list(range(109)):
        discrepancies.append("missing gain")
    bad = [i for i in sorted(values) if values[i]=="ambiguous"]
    unknown = [i for i in sorted(values) if values[i]=="open"]
    stats = [r["stats"] for r in rows.values() if "word" in r]
    return dict(scale=U,word_samples=sum(len(r.get("word","")) for r in rows.values()),
                ambiguous=bad,unresolved_gains=unknown,earliest=min(bad) if bad and not unknown else None,
                refinements=sum(v["refinements"] for v in stats),max_cells=max(v["max_cells"] for v in stats),
                min_margin_x24=min(v["margin_x24"] for v in stats),
                flags=discrepancies+unknown)


if __name__=="__main__":
    run("observer-writer-bounds",PARTS,FILES,evaluate,review)
