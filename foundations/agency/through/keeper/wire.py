"""Ticked return circuit. No actor is given spin or disturbance labels."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import sqrt
from .bit import truth
from ..twins.route import pair,crossing,BITS

SIGNS = (-1,1)


@lru_cache(None)
def spin(v,x,y,sealed=False):
    if sealed:
        # Store a fair orientation and a mismatch before either setting.
        # The second source has an extra channel carrying x.
        return {(a,a^(x&y)^f):(1+(-1)**f*float(v))/4 for a,f in product(BITS,repeat=2)}
    # Visibility through an independent reversal after measuring the spin.
    table = pair(x,y)
    p = (1+sqrt(2)*float(v))/2
    if not 0<=p<=1+1e-14:
        raise ValueError("unphysical contrast")
    return {(a,b):p*t+(1-p)*table[1-a,b] for (a,b),t in table.items()}


def arrivals(n,distance,slack):
    """Visits commit at tick 5. All but the last report have full spacing.

    A closed receiver discards an outstanding report at its cut. No overlap
    between successive usable hints and no hidden register in the delay line.
    """
    if distance<=4:
        raise ValueError("remote setting could arrive before the first sampling")
    return 0 if slack is None else n-int(slack<distance)


def act(outcome,flip,polarity):
    return crossing("live",outcome,0,0,None,int(polarity<0),flip)


@lru_cache(None)
def launch(v,m,mode):
    """Registers compared only after the remote visit and its tag have arrived."""
    obs = {}
    local = [0.,0.]
    for x,y,j,k in product(BITS,repeat=4):
        for (a,b),mass in spin(v,x,y,mode=="sealed").items():
            r,done = act(a,j,m)
            w,finished = act(b,k,m if mode=="together" else 1)
            if not (done and finished):
                raise ValueError("unfinished calibration")
            local[r^j] += mass/16
            # One ephemeral register for r XOR j, physical tags and the settings.
            z = (-1)**(r^j^w^k^(x&y))
            obs[z] = obs.get(z,0.)+mass/16
    if any(abs(q-.5)>1e-12 for q in local):
        raise ValueError("local leak")
    return obs


def persist(word,v,c,mode):
    """Average over histories. Only the one-bit b survives each update."""
    state = {(1,1):.5,(-1,1):.5}
    for digit in word:
        updated = {}
        for (m,b),p in state.items():
            for h in SIGNS:
                for z,signal in launch(v,h,mode).items():
                    key = (h,truth(int(digit,16),b,z))
                    updated[key] = updated.get(key,0.)+p*(1+h*m*c)*signal/2
        state = updated
    return state


@lru_cache(None)
def final(v,m,b,mode):
    """First the memory corrects the actor. Then a late observer combines visits."""
    raw = tagged = original = task = 0.
    replacement = mode in ("substitute","one","both","forged")
    for x,y,j,k in product(BITS,repeat=4):
        for (a,w),t in spin(v,x,y,mode=="sealed").items():
            other = spin(v,x,y) if replacement else {(a,w):1.}
            for (u,s),q in other.items():
                if replacement:
                    # The substitute receives the final tags only on explicit leaks.
                    r,done = act(u,j if mode!="substitute" else 0,b*m if mode=="forged" else 1)
                    remote,end = act(s,k if mode in ("both","forged") else 0,1)
                else:
                    r,done = act(a,j,b*m)
                    remote,end = act(w,k,m if mode=="together" else 1)
                weight = q*t/16
                sign = (-1)**(r^remote^(x&y))
                raw += 4*weight*sign
                tagged += 4*weight*sign*(-1)**(j^k)
                original += weight*(-1)**(r^j^a)
                task += weight*(done & end)
    return raw,tagged,original,task


@lru_cache(None)
def code(v,c,n):
    if not n:
        return "",F(0)
    # The program is installed before launch. The actor never sees the table.
    import json
    from pathlib import Path
    rows = json.loads(Path(__file__).with_name("keepbit.json").read_text())["results"]
    row = next(r for r in rows.values() if r.get("v")==str(v) and r["c"]==str(c))
    spec = row["rows"][n-1]
    return spec["word"],F(spec["best"])


def trial(n,v,c,gap,distance,slack,mode):
    d = arrivals(n,distance,slack)
    if mode=="together":
        # A common mask cancels from the hints, so use the fixed plus correction.
        d = 0
    word,ref = code(v,c,d)
    delay = gap+(n-d if d else 0)
    corr = float(ref*c**delay)
    totals = [0.]*4
    for (old,b),p in persist(word,v,float(c),mode).items():
        for m in SIGNS:
            weight = p*(1+old*m*float(c**delay))/2
            for i,res in enumerate(final(v,m,b,mode)):
                totals[i] += weight*res
    raw,decoded,original,task = totals
    expected = 0. if mode in ("substitute","one","both","forged") else corr
    goal = 1. if mode in ("together","both") else 0. if mode in ("substitute","one") else corr
    error = max(abs(original-expected),abs(1-task),abs(decoded-4*float(v)*goal),
                abs(raw-4*float(v)*(mode=="substitute")))
    return dict(word=word,decoded=decoded,raw=raw,correlation=original,task=task,error=error)
