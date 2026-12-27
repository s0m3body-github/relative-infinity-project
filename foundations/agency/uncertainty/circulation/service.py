"""Learn from physical wins. The program and its evaluation use disjoint information."""
from functools import lru_cache
from math import sqrt
import numpy as np
from . import policy, target

P = [policy.quantum(level) for level in policy.LEVEL]
BLIND = max(.75,sum(P)/len(P))
ROOT = sqrt(2)
D = 4*policy.BASE
ZERO = (0,0)


def plus(x,y):
    return x[0]+y[0],x[1]+y[1]


def success(z,n):
    # Multiply by D times the winning probability for material n.
    x,y = z
    return (x*(D//2)+2*y*n,y*(D//2)+x*n)


def positive(z):
    x,y = z
    if y<0:
        return x>0 and x*x>2*y*y
    if x<0:
        return 2*y*y>x*x
    return x or y


def value(z,units):
    return z[0]/units+ROOT*(z[1]/units)


def terminal(g):
    # Marginal masses of ONE ordered word of each weight in units D^-g.
    end = [ZERO]*(g+1)
    for n in policy.LEVEL:
        a,b = [(1,0)],[(1,0)]
        for _ in range(g):
            a.append(success(a[-1],n))
            b.append(success(b[-1],-n))
        for j in range(g+1):
            x,y = a[j]
            u,v = b[g-j]
            end[j] = plus(end[j],(x*u+2*y*v,x*v+y*u))
    return end


def compile_plan(g):
    # V is scaled advantage over permanent fallback. Each entry is four
    # times an unnormalized future excess, with uniform prior suppressed.
    mass = terminal(g)
    gain = [ZERO]*(g+1)
    choices,greedy,invest = [],[],{}
    for t in range(g-1,-1,-1):
        parent = [plus(x,y) for x,y in zip(mass,mass[1:])]
        next_gain = []
        play = now = ""
        for j,total in enumerate(parent):
            win = mass[j+1]
            margin = tuple(4*a-3*b for a,b in zip(win,total))
            take = plus(margin,plus(gain[j],gain[j+1]))
            active = bool(positive(take))
            instant = bool(positive(margin))
            play += "1" if active else "0"
            now += "1" if instant else "0"
            if active and positive((-margin[0],-margin[1])):
                # Normalize to this particular record. Keep the signs exact.
                invest[t,j] = (value(margin,4*total[0])/value(total,total[0]),
                               value(take,4*total[0])/value(total,total[0]))
            next_gain.append(take if active else ZERO)
        choices.append(play)
        greedy.append(now)
        gain,mass = next_gain,parent
    units = len(P)*D**g
    assert mass==[(units,0)]
    choices.reverse()
    greedy.reverse()
    live = {0}
    witness = None
    for t,row in enumerate(choices):
        for j in sorted(live):
            if (t,j) in invest and witness is None:
                witness = [t,j,*invest[t,j]]
        live = {b for j in live if row[j]=="1" for b in (j,j+1)}
    return dict(table=choices,greedy=greedy,witness=witness,
                score=.75+value(gain[0],4*g*units))


@lru_cache(None)
def touch(flag,deadline,step):
    # With unit incoming speed the centre of mass is (-1+t)/2. At
    # separation the relative position is +1 on reflection or -1 on
    # passage. Afterwards the freely travelling target must cross x=4.
    row = target.receiver.strike(flag,1.,step)
    speed = row["target"]
    relative = 1 if speed>.5 else -1
    at_exit = (row["time"]-1+relative)/2
    when = row["time"]+(4-at_exit)/speed if speed>.5 else None
    seen = int(when is not None and when<=deadline)
    return dict(seen=seen,crossing=when,departure=at_exit,error=row["error"])


def forward(table,actual,recorded):
    # Actual rates are used by the scorer alone. At a live cell the
    # controller sees its physical counter and the next fixed gate row.
    alive = np.ones((len(actual),1))
    wins = contacts = 0.
    for row in table:
        use = alive*np.array([int(x) for x in row])
        visits = use.sum(axis=1)
        contacts += np.mean(visits)
        wins += np.mean(.75+(actual-.75)*visits)
        passed = use*recorded[:,None]
        alive = np.pad(passed,((0,0),(1,0)))+np.pad(use-passed,((0,0),(0,1)))
    return float(wins/len(table)),float(contacts)


def stream(depth,period,extra):
    # Change empty travel or add a repeated copy of the active region.
    # A path has at most ten contacts before the original gate position.
    assert period>=64 and period%64==0
    blocks = period//64 if extra else 1
    strength = 1.
    for _ in range(blocks):
        strength *= target.game.travel(depth,"single")[1]
    result = target.blocks(strength)
    return target.game.pointer(np.array(result["held"]))[0]


def verify(g):
    compiled = compile_plan(g)
    plan = compiled["table"]
    probs = np.array([stream(i,64,False) for i in range(1,11)])
    lo,hi = [touch(f,10,.04)["seen"] for f in (0,1)]
    observed = lo+(hi-lo)*probs
    score,n = forward(plan,probs,observed)
    blind = np.full(len(probs),probs.mean())
    greedy = forward(compiled["greedy"],probs,observed)[0]
    # Replace the signal by a separately prepared independent complete
    # win tape from an unrelated exposure with the same prior.
    tape = forward(plan,np.repeat(probs,len(P)),np.tile(probs,len(P)))[0]
    redraw = forward(plan,blind,blind)[0]
    early = forward(plan,probs,np.zeros_like(probs))[0]
    reversal = forward(plan,probs,1-probs)[0]
    informed = float(np.maximum(.75,probs).mean())
    error = max(abs(score-compiled["score"]),max(abs(probs-P)))
    ok = (error<1e-10 and max(tape,redraw)<=BLIND+1e-10 and
          max(BLIND,greedy)<=score+1e-10 and score<=informed+1e-10)
    return dict(flags=[] if ok else ["game"],games=g,score=score,greedy=greedy,
                oracle=informed,fixed=BLIND,tape=tape,early=early,inverted=reversal,
                redraw=redraw,visits=n,witness=compiled["witness"],error=float(error),
                controls=plan if g<=32 else None)
