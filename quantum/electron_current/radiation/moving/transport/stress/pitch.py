"""Separately perturb the prepared strength and the inverse interaction in a field."""
from decimal import Decimal as D, localcontext
from math import pi
from pathlib import Path

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import edges
from .challenge import compare, previous
from .response import cutoff
from .spectrum import Ring
from .splitting import STEPS

HERE = Path(__file__).parent
FILES = [HERE/name for name in ("test_pitch.py","pitch.md","pitch-push.json","edges.py",
                                 "records/interval.json","challenge.py","rule.py","spectrum.py",
                                 "splitting.py","response.py")]
VERSIONS = ("original","preparation","source","both")
PARTS = ["tests","prediction",*(f"{law}-{fix}-{n}-{j}" for n in (64,48)
                  for law in ("bare","half") for fix in VERSIONS for j in (99,101)
                  if n!=48 or fix!="original")]


def estimate(law):
    """Only flat input and the analytical continuum evaluation enter the forecast."""
    states = edges.levels()
    key = "minimal" if law=="bare" else "half"
    target = edges.interval(states,key)
    interval = states[1]["energy"]-states[0]["energy"]
    c = D(str(cutoff()))
    contributions = []
    for z,f in zip(states,(D(".99"),D("1.01")),strict=True):
        s,e = z["s"],z["energy"]
        def y(delta):
            state = edges.forms(s+delta,edges.STAR)
            return state[key]*state["energy"]
        dt = D("1e-22")
        derivative = (y(dt)-y(-dt))/(2*dt)
        n = edges.loop(s)[1]/(4*edges.PI)
        shift = c*(1/f-1)/n
        contributions.append((shift*(derivative-target/(2*e)),-c/(e*n)))
    first,second = [(b-a)/interval for a,b in zip(*contributions)]
    return dict(target=float(target),coefficients=dict(original=float(first+second),
                preparation=float(second),source=float(first),both=0.))


class PreparedRing(Ring):
    def __init__(self,n,j,fix):
        super().__init__(float(edges.STAR),n,128)
        f = j/100
        self.c = cutoff() if fix in ("source","both") else 0.
        if fix in ("preparation","both"):
            shift = cutoff()*self.h**2
            self.lam = 1/((1/self.lam-shift)/f+shift)
        else:
            self.lam *= f

    def interaction(self,sigma,law,correction):
        # Curvature belongs to the scalar operators. The two endpoints retain
        # their local strength variation under either scalar prescription.
        return super().interaction(sigma,"matched" if self.c else law,self.c)

    def stability(self,d,xi,correction):
        return super().stability(d,xi,self.c)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_pitch")
    if part=="prediction":
        with localcontext() as ctx:
            ctx.prec = 64
            return dict(bare=estimate("bare"),half=estimate("half"),flags=[])
    law,fix,n,j = part.split("-")
    ring = PreparedRing(int(n),int(j),fix)
    flat = ring.solve(0.,law)
    parity = abs(flat["even"]-flat["odd"])
    samples,rates = [],[]
    for eps in STEPS:
        a,b = [ring.solve(sign*eps,law) for sign in (1,-1)]
        samples.extend((a,b))
        parity = max(parity,abs(a["even"]-b["odd"]),abs(a["odd"]-b["even"]))
        rates.append(((a["even"]-a["odd"])-(b["even"]-b["odd"]))/(2*eps))
    coarse,fine = [(4*b-a)/3 for a,b in zip(rates,rates[1:])]
    return dict(flat=flat,lam=ring.lam,h=ring.h,C=ring.c,samples=samples,rates=rates,
                coarse=coarse,fine=fine,parity=parity,flags=[] if parity<1e-9 else ["parity"])


def review(rows):
    flags,results = [],{}
    earlier = previous("interval")
    if earlier["audit"]["flags"]!=["bare","half"]:
        raise ValueError("missing original interval failures")
    for law in ("bare","half"):
        estimate = rows["prediction"][law]
        results[law] = {}
        for fix,k in estimate["coefficients"].items():
            data = {}
            for n in (48,64):
                if n==48 and fix=="original":
                    pair = [earlier["results"][f"{law}-48-{j}"] for j in (99,101)]
                else:
                    pair = [rows[f"{law}-{fix}-{n}-{j}"] for j in (99,101)]
                point = compare(*pair)
                shift = point["fine"]-estimate["target"]
                predicted = k*(2*pi/(float(edges.STAR)*n))**2
                data[str(n)] = dict(**point,shift=shift,predicted=predicted,residual=shift-predicted)
            change = abs(data["64"]["fine"]-data["48"]["fine"])
            results[law][fix] = dict(data=data,change=change)
            if (max(abs(data["64"]["shift"]),change)>=5e-5 or abs(data["64"]["residual"])>=5e-7
                    or max(z["field"] for z in data.values())>=1e-6):
                flags.append(law+"-"+fix)
        if abs(results[law]["both"]["data"]["64"]["shift"])>=abs(results[law]["original"]["data"]["64"]["shift"]):
            flags.append(law+" improvement")
    return dict(flags=flags,comparisons=results)


if __name__=="__main__":
    run("emitter-pitch",PARTS,FILES,evaluate,review)
