"""One qubit, a classical pointer and finite rotors at the same deadline."""
from math import pi,cos,sin
from .batch import submit,tests
from .pointer import angle,density,expected,rotor,path
from .bit import ceiling
from fractions import Fraction as F

PERSIST = (0.,.5,.75,.9,.95,.99,1.)
V = (.1,.25,.5,.7)
PARTS = [str(n) for n in range(len(PERSIST)*len(V))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.keeper.test_pointer")
    i,j = divmod(int(k),len(PERSIST))
    v,c = V[i],PERSIST[j]
    flags = []
    error = 0.
    traces = []
    rows = []
    lim = float(ceiling(F(str(v)),F(str(c))))
    for n in (*range(1,17),32,64):
        phi = angle(n,v)
        out = expected(v,c,n,phi)
        if c==1:
            error = max(error,abs(out-((cos(phi)+1j*v*sin(phi))**n).imag))
        read = []
        for strength,period,key in ((0.,1,1.),(.2,1,1.),(.5,1,1.),(.9,1,1.),
                                    (1.,1,1.),(1.,4,1.),(0.,1,.99),(0.,1,.95)):
            check = density(v,c,n,phi,strength,key,period)
            error = max(error,abs(check-expected(v,c,n,phi,strength,key,period)))
            read.append(check)
        wheels = []
        for size in (4,8,16,24,32,48,64,96,128,256):
            step = int(phi*size/(2*pi)+.5)
            corr = rotor(v,c,n,size,step)
            error = max(error,abs(corr-expected(v,c,n,step*2*pi/size)))
            wheels.append([size,step,corr])
        rows.append(dict(n=n,angle=phi,ideal=out,read=read,wheels=wheels))
        # A perfect X observation preserves the old X bias. Depolarization does not.
        for theta in (.35,phi):
            project = density(v,c,n,theta,strength=1.)
            reset = density(v,c,n,theta,key=0.)
            predicted = v*sin(theta)*(c*cos(theta))**(n-1)
            error = max(error,abs(predicted-project),abs(reset-(v*sin(theta) if n==1 else 0)))
            if n==8 and theta==.35:
                traces.append([project,reset,predicted])
    paths = [path(v,c,5,.31,s) for s in (0.,.2,.5,.9,1.)]
    error = max(error,*(r["error"] for r in paths))
    if error>1e-10:
        flags.append("physical")
    if v==.7 and c==1 and rows[15]["ideal"]<=lim:
        flags.append("crossing")
    return dict(flags=flags,v=v,c=c,ceiling=lim,rows=rows,error=error,
                records=sum(r["records"] for r in paths),trace=traces[0])


def review(rows):
    a = [rows[k] for k in PARTS]
    base = a[-1]
    return dict(flags=[],tests=rows["tests"]["tests"],cases=len(a),base=base["rows"][15],
                exceeds=[w["n"] for w in base["rows"] if w["ideal"]>base["ceiling"]],
                records=sum(x["records"] for x in a),error=max(x["error"] for x in a),
                recheck=[(x["c"],x["trace"]) for x in a if x["v"]==.7])


if __name__=="__main__":
    submit("pointer",PARTS,["pointer.py","test_pointer.py","clock.md","bit.py","../twins/spin.py"],
           evaluate,review)
