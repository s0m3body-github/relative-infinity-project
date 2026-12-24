"""Small sinusoidal drive on a stationary pair in a closed ring or with outgoing perturbations."""
import sys
import json
import unittest
from . import cancellation as p, composition as m
import numpy as np
from scipy.linalg import solve as linear
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

NAME = "recurring-cosmos-frequency-run"
RECIPE = p.r.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {**p.SOURCES,"frequency_grid":sha(RECIPE),
           **{k:sha(p.r.HERE/k) for k in ("frequency.md","frequency.py","test_frequency.py","composition.py")}}
LEVELS = dict(inferred=m.INFERRED,forecast=p.AT,old=.5,passive=0.,left=m.INFERRED,right=m.INFERRED)


def solve(level,L,order,nu,opened,bordered=True):
    g = p.Grid(L,order)
    n,I = g.n,g.I
    gains = [1.01 if level=="left" else 1.,1.01 if level=="right" else 1.]
    load = LEVELS[level]
    s = g.solve(p.BASE,load,gains)
    gamma = np.sqrt(complex(p.c.OMEGA**2-nu**2)).conjugate()/p.c.SPEED
    l = np.cosh(gamma*g.x)
    if opened:
        right = np.exp(-gamma*(g.H-g.x))
        den = gamma*np.exp(gamma*g.H)
    else:
        right = np.cosh(gamma*(g.H-g.x))
        den = gamma*np.sinh(gamma*g.H)
    kernel = -load*g.mu**2/den*(right[:,None]*I*l+l[:,None]*(g.W-I)*right)
    complex_case = opened and nu>p.c.OMEGA
    if not complex_case:
        kernel = kernel.real
    dtype = complex if complex_case else float
    J = np.eye(8*n,dtype=dtype)
    rhs = np.zeros(8*n,dtype=dtype)
    dh = np.zeros((n,8*n),dtype=dtype)
    def slices(j):
        return [slice(i*n,(i+1)*n) for i in range(4*j,4*j+4)]
    for j,k in enumerate(gains):
        a,b,r,t = slices(j)
        dh[:,a] = kernel*(4*k*s.A[j])
        dh[:,b] = kernel*(-4*k*s.B[j])
    for j,k in enumerate(gains):
        a,b,r,t = slices(j)
        A,B,w = s.A[j],s.B[j],s.w[j]
        D = A*A+B*B
        mass = 1+k*s.h
        J[a,a.start] -= 1.
        J[r,r.start] -= 1.
        J[a,a] += I*(2*A*B)
        J[a,b] += I*(mass+w+D+2*B*B)
        J[a,t] -= I
        J[b,a] -= I*(w-mass+D+2*A*A)
        J[b,b] -= I*(2*A*B)
        J[b,r] += I
        J[r,b] -= I*nu**2
        J[r,r] += I*(2*A*B)
        J[r,t] += I*(mass+w+D-2*A*A)
        J[t,a] += I*nu**2
        J[t,r] += I*(mass-w-D+2*B*B)
        J[t,t] -= I*(2*A*B)
        for group,profile in ((a,B),(b,A)):
            mat = I*(k*profile)
            J[group] += mat@dh
            rhs[group] = -mat.sum(axis=1)
        J[a.start,a],J[a.start,b] = g.W*A,g.W*B
        J[r.start,b.stop-1] = 1.
    if bordered:
        # Boundary flux is A t - B r. Its charge identity alone is
        # poorly conditioned when A is exponentially small at H.
        J = np.pad(J,((0,2),(0,2)))
        rhs = np.pad(rhs,(0,2))
        for j in range(2):
            _,_,_,t = slices(j)
            J[t,8*n+j] = -I@s.A[j]
            J[8*n+j,t.stop-1] = 1.
    solution = linear(J,rhs)
    x = solution[:8*n]
    ph = dh@x
    rates,tail,width,norm = [],0.,[],[]
    phase_error = 0.
    def pair(z):
        return [float(z.real),float(z.imag)]
    for j in (0,1):
        a,b,r,t = slices(j)
        rates.append(-x[r.start]/(s.w[j]*s.A[j,0]))
        tail = max(tail,abs(x[t.stop-1]))
        for y,z in ((x[r],s.A[j]),(x[t],s.B[j])):
            phase_error = max(phase_error,float(np.max(abs(y+s.response[j]*s.w[j]*z))))
        width.append(pair(-2*x[a.start]/s.A[j,0]))
        drho = 4*(s.A[j]*x[a]+s.B[j]*x[b])
        norm.append(float(np.sqrt(abs(2*g.W@(abs(drho)**2)))))
    diff = rates[1]-rates[0]
    power = -nu*gamma.imag*abs(ph[-1])**2/(load*p.c.OMEGA**2) if complex_case and load else 0.
    # No division by the carrier difference in the phase diagnostic.
    return dict(response=[pair(v) for v in rates],difference=pair(diff),magnitude=float(abs(diff)),
        phase=float(np.angle(rates[1]/rates[0])),field=float(abs(ph[0])),radiation=float(power),
        width=width,density=norm,tail=float(tail),residual=float(np.max(abs(J@solution-rhs))),
        gauge=float(np.max(abs(solution[-2:]))) if bordered else None,
        phase_profile=phase_error if nu==0 else None,
        equilibrium=s.contrast,static_error=float(max(abs(np.array(rates)-s.response))))


def trial(key):
    level,L,nu,edge = key.split("_")
    def get(n):
        return solve(level,int(L),n,float(nu),edge=="open")
    a,b = get(96),get(144)
    change = float(np.linalg.norm(np.array(a["difference"])-b["difference"]))
    return dict(fine=b,coarse=a,change=change,resolved=b["magnitude"]>4*max(change,1.e-13),
                phase_change=abs(a["phase"]-b["phase"]),power_change=abs(a["radiation"]-b["radiation"]))


def summary():
    jobs,inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    data = {k:jobs[k,]["row"] for k in GRID["part"]}
    flags = []
    for key,v in data.items():
        level,L,nu,edge = key.split("_")
        if "lost" in v:
            flags.append(key)
            continue
        row = v["fine"]
        if (row["tail"]>1.e-7 or row["residual"]>1.e-8 or row["gauge"]>1.e-8 or
                (nu=="0" and edge=="closed" and row["phase_profile"]>1.e-8) or
                (nu=="0" and edge=="closed" and row["static_error"]>1.e-9)):
            flags.append(key)
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_frequency"))
    if not tests.wasSuccessful():
        flags.append("tests")
    return dict(tests=tests.testsRun,flags=flags,sources=SOURCES,inputs=inputs,rows=data)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        try:
            row = trial(key)
        except (ArithmeticError,np.linalg.LinAlgError,ValueError) as exc:
            row = dict(lost=str(exc))
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=row))
        verdict("diagnostic")
    else:
        results = summary()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
