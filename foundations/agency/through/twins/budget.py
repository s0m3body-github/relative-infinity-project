"""Plan a fixed-size test of mean joint transmission, allowing adaptive histories."""
import json
from functools import lru_cache
from math import floor,log,sqrt
from pathlib import Path
from scipy.optimize import linprog
from scipy.stats import binom


def envelope(d,leak,quantum):
    clean = 1-leak
    score = 4*min(clean,d)
    if quantum:
        score = min(score,2*clean+4*(sqrt(2)-1)*(min(d,clean)-clean/2))
    return 4*leak+score


@lru_cache(None)
def modes():
    rows = json.loads(Path(__file__).with_name("twinmark.json").read_text())["results"]
    return [v for k in range(16) for v in rows[str(k)]["rows"]]


def frontier(d,leak,quantum):
    v = modes()
    obj = [-x[1 if quantum else 2] for x in v]+[-4.]
    ans = linprog(obj,A_ub=[[x[0] for x in v]+[0],[0]*len(v)+[1]],b_ub=[d,leak],
                  A_eq=[[1.]*len(obj)],b_eq=[1.],method="highs")
    if not ans.success:
        raise ValueError(ans.message)
    return abs(-ans.fun-envelope(d,leak,quantum))


def plan(d,visibility,loss,leak,quantum):
    null = .5+envelope(d,leak,quantum)/8
    alt = .5+sqrt(8)*visibility*(1-loss)**2/8
    if alt<=null:
        return None
    for j in range(1,41):
        n = 2**j
        k = floor(n*null+sqrt(n*log(20)/2))+1
        if k<=n*alt-sqrt(n*log(10)/2):
            return dict(n=n,k=k,null=null,alt=alt,power=float(binom.sf(k-1,n,alt)),
                        boundary=float(binom.sf(k-1,n,null)))
    raise ArithmeticError("grid too short")


def study(j):
    d = (.25,.5,.6,.7,.75,.9,.95,.99)[j%8]
    choice = (0.,.001,.01,.05)[j//8]
    rows = []
    worst = 0.
    flags = []
    for q in (True,False):
        worst = max(worst,frontier(d,choice,q))
        for v in (1.,.99,.9,.8):
            for loss in (0.,.001,.01,.05):
                outcome = plan(d,v,loss,choice,q)
                rows.append(dict(target=d,leak=choice,quantum=q,v=v,loss=loss,plan=outcome))
                if outcome and (outcome["power"]<.9 or outcome["boundary"]>.05):
                    flags.append("probability")
    return dict(flags=flags if worst<1e-10 else ["envelope"],gap=worst,rows=rows)
