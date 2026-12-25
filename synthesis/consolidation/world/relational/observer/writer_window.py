"""Derivative, response classes, independent prefix checks and physical transfers."""
import cmath
from fractions import Fraction as Q
import json
from math import acos, cos, sin, sqrt, pi, hypot
from pathlib import Path
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from ..reflector.batch import run, tests
from . import tandem, writer, writer_bounds as cert
from .alignment import pi_bounds
from .writer_bounds import U


HERE = Path(__file__).parent
FILES = tandem.FILES+[HERE/f for f in ("writer_bounds.py","writer-window-protocol.md",
    "writer-window-push.json","test_writer_window.py","isolation_margin.py","reliability.py",
    "observer-tandem.json","observer-writer-bounds.json","observer-writer.json","../exchange-results.json")]
PARTS = (["tests","angle","flow","ode","hidden"]+[f"slope-{i}" for i in range(28)]
         +[f"mirror-{m}-{j}" for m in (1,3) for j in (2,3,4,6)]+[f"clock-{i}" for i in range(16)])


def kernel(x):
    return 1.5*pi*sin(pi*x/2)**2


def solution(length):
    def rhs(x,y):
        p,q = kernel(x),kernel(length-x)
        a,b,c = y
        return -p*b,p*a-q*c,q*b
    r = solve_ivp(rhs,(0.,length),(1.,0.,0.),dense_output=True,method="DOP853",
                  rtol=2.e-13,atol=2.e-15,max_step=.025)
    if not r.success:
        raise ArithmeticError(r.message)
    return r.sol


def derivative(j):
    L = j/100
    y = solution(L)
    def f(x):
        a,b,c = y(x)
        s,h,z = y(L-x)
        return kernel(x)*kernel(L-x)*(a*s-c*z)
    exact = float(quad(f,0,L,epsabs=1.e-12)[0])
    h = 1.e-5
    fd = float((solution(L+h)(L+h)[2]-solution(L-h)(L-h)[2])/(2*h))
    B = 3*pi**3/8
    low = B**2*L**5/30*(1-pi*pi*L*L/21-B*B*L**6/126)
    return dict(j=j,formula=exact,difference=fd,lower=low,error=abs(fd-exact))


def halfwidth():
    # A numerical root only selects candidate endpoints for a sign certificate.
    def gap(x):
        return writer.calculation(1,(x+4)/20)[0]-1/24
    angle = brentq(gap,4,11.2,xtol=1.e-12)
    centre = round(angle*10**6)*10**12
    a,b = centre-40*10**12,centre+40*10**12
    levels = []
    for cells in (2048,8192,32768,65536,131072):
        pairs = [cert.action(*cert.flight(x),cells) for x in (a,b)]
        edge = "".join(cert.bit(*v) for v in pairs)
        levels.append(dict(cells=cells,enclosures=pairs,signs=edge))
        if edge=="10":
            break
    limit = Q(84,100)
    lower = 1-10*limit**2/21-12**2*limit**6/126
    span = 2*cert.flight(0)[1]
    ok = edge=="10" and 4*U<a<b<112*U//10 and span<U*limit and lower>0
    return dict(approx=angle,scale=U,bracket=[a,b],levels=levels,length_upper=span,
                derivative_factor=str(lower),flags=[] if ok else ["bracket or reach"])


def messages(h,lo,hi):
    """Sweep all gain breakpoints in a proven order. The tie is the off-side pattern."""
    start,end = Q(99,100),Q(101,100)
    if not 4*U<lo<=hi<90*U:
        raise ValueError("arc width")
    crossings = []
    pattern = []
    for n in range(h+1):
        a = cert.fold(n*99*U//5-4*U,n*99*U//5-4*U)[0]
        if lo<=a<=hi:
            raise ValueError("unresolved starting bit")
        pattern.append("1" if a<lo else "0")
        if not n:
            continue
        for k in range(n//16+2):
            for sign in (-1,1):
                l,r = sorted(Q((360*k+4)*U+sign*t,20*n*U) for t in (lo,hi))
                if r<start or l>end:
                    continue
                if l<=start or r>=end:
                    raise ValueError("endpoint meets a cut")
                crossings.append((l,r,n,sign))
    last = start
    seen = ["".join(pattern)]
    table = []
    for l,r,n,sign in sorted(crossings):
        if l<=last or pattern[n]!=("0" if sign==-1 else "1"):
            raise ValueError("order or crossing direction")
        pattern[n] = "1" if sign==-1 else "0"
        seen.append("".join(pattern))
        table.append([str(l),str(r),n,sign])
        last = r
    count = len(set(seen))
    return dict(count=count,bits=(count-1).bit_length(),intervals=len(seen),cuts=table,patterns=seen)


def phase_output(n,turn):
    # Project the two orthogonal unit modes onto their equal in-phase superposition.
    projection = (sqrt(2/3)+cmath.exp(2j*pi*turn*n)/sqrt(3))/sqrt(2)
    return int(abs(projection)**2>.5)


def tick_output(n,omega):
    t = n*2*pi*sqrt(2)
    angle = acos(omega)
    amplitude = sin(angle)*cmath.exp(-1j*omega*t)/cos(angle/2)
    return int((2*amplitude).real>0)


def phase_code():
    # Squared contrast of extreme coherent projections vs diameter 2 epsilon.
    lo,hi = pi_bounds()
    def compare(length,count):
        x,y = length*hi/(2*count),length*lo/(2*(count-1))
        a = Q(8,9)*(x-x**3/6+x**5/120)**2
        b = Q(8,9)*(y-y**3/6)**2
        return 0<x<y<1 and a<Q(1,2500)<b
    z = [compare(Q(1,8),10),compare(Q(2),149)]
    word = "".join(str(phase_output(i,1/18)) for i in range(36))
    suffix = writer.suffixes(word[:18])
    ok = all(z) and word[:18]==word[18:] and not suffix["missing"]
    return dict(word=word,visible=suffix,diameters=z,initial_intensity_states=1,flags=[] if ok else ["phase"])


def mirror(m,j):
    history = json.loads((HERE.parent/"exchange-results.json").read_bytes())["results"][f"mass{m}-e{j}"]["history"]
    k = Q(1,10**j)
    trace = 2+2*k*(1+Q(1,m))
    x,y,a,b = Q(1),Q(1),trace-1,1+2*k/m
    defect = []
    ones = 0
    i = 0
    off = None
    while i<8 or off is None:
        ratio = 1/(x*y)
        if i<8:
            raw = history[2*i]
            p = 0 if i==0 else history[2*i-1]["p_right"]
            observed = raw["incoming"]*(hypot(m,p)-p)/m
            defect.append(observed/float(k*ratio)-1)
        if ratio>Q(1,2):
            ones += 1
            prev = float(ratio)
        elif off is None:
            off = float(ratio)
        x,a = a,trace*a-x
        y,b = b,trace*b-y
        i += 1
    return dict(ones=ones,states=ones+1,bits=ones.bit_length(),last_on=prev,first_off=off,
                signed_relative=defect,flags=[] if max(map(abs,defect))<1.e-9 else ["archive"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_writer_window")
    if part in ("flow","ode"):
        # A new polarization, with all previously issued solvers unchanged.
        tandem.CASES["early-low"] = (36,.99)
        return tandem.evaluate(part+"-early-low")
    if part=="angle":
        return halfwidth()
    if part=="hidden":
        return phase_code()
    mode,*nums = part.split("-")
    if mode=="mirror":
        return mirror(*map(int,nums))
    k = int(nums[0])
    if mode=="slope":
        values = [derivative(j) for j in range(3*k+1,min(3*k+4,84))]
        return dict(data=values,flags=[v["j"] for v in values
            if not (v["error"]<1.e-7 and v["formula"]>=v["lower"]>0)])
    times = range(512*k,512*(k+1)+int(k==15))
    # cos(2 pi t) positive within 1/4 turn of zero. Compare in integer arithmetic.
    word = ""
    flags = []
    margin = U
    for n in times:
        a,b = cert.fold(180*n*cert.ROOT,180*n*(cert.ROOT+1))
        bit = int(b<90*U)
        margin = min(margin,abs(b-90*U),abs(a-90*U))
        if (a<=90*U<=b or tick_output(n,.5)!=bit or phase_output(n,1/sqrt(2))!=bit
                or tick_output(n,1/(2*sqrt(2)))!=int(n%2==0)):
            flags.append(n)
        word += str(bit)
    return dict(word=word,margin_degrees=float(margin/U),flags=flags)


def review(rows):
    a,b = rows["angle"]["bracket"]
    flags = []
    data = [v for k,row in rows.items() if k.startswith("slope-") for v in row["data"]]
    if sorted(v["j"] for v in data)!=list(range(1,84)):
        flags.append("derivative grid")
    word = "".join(rows[f"clock-{j}"]["word"] for j in range(16))
    step = {str(2**j):writer.minimal(word[:2**j+1]) for j in range(4,14)}
    source = json.loads((HERE/"observer-writer-bounds.json").read_bytes())
    matches = 0
    for name,row in source["results"].items():
        if "word" not in row:
            continue
        kind,k = name.split("-")
        base = 128*int(k) if kind=="irr" else 0
        for i,sign in enumerate(row["word"],base):
            lo,hi = cert.fold(*cert.phase(i,"irr" if kind=="irr" else k))
            if (sign=="1" and hi<a) or (sign=="0" and lo>b):
                matches += 1
            else:
                flags.append([name,i,"arc"])
    high = json.loads((HERE/"observer-tandem.json").read_bytes())["results"]
    for mode in ("flow","ode"):
        if any(z["decision"] for z in rows[mode]["levels"][-1]["records"]) or not all(
                z["decision"] for z in high[mode+"-post"]["levels"][-1]["records"]):
            flags.append("early ambiguity")
    delta = float(np.max(abs(tandem.vector(rows["flow"]["levels"][-1])-tandem.vector(rows["ode"]["levels"][0]))))
    if delta>=1.e-5:
        flags.append("solver")
    calibration = {}
    if not rows["angle"]["flags"]:
        for h in (35,36,54,108):
            try:
                calibration[str(h)] = messages(h,a,b)
            except ValueError as exc:
                flags.append([h,str(exc)])
        if "108" in calibration and sorted(set(z[2] for z in calibration["108"]["cuts"]))!=source["audit"]["ambiguous"]:
            flags.append("interval scan")
    else:
        flags.append("window")
    return dict(word_matches=matches,transfer=step,calibration=calibration,
                derivative_error=max(v["error"] for v in data),difference36=delta,flags=flags)


if __name__=="__main__":
    run("observer-writer-window",PARTS,FILES,evaluate,review)
