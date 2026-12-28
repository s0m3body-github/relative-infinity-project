"""An original must operate for a further round with the scored answer latched."""
from fractions import Fraction as F
from functools import lru_cache

from ..lifetime.cell import D, branch
from ..lifetime.forward import visible
from ..lifetime.mark import RULES
from .demand import crossings, envelope, value


@lru_cache(None)
def deliveries(e, m):
    """Survival tickets under the two polarities for each complete local policy."""
    totals = []
    for rule in RULES:
        left = right = 0
        for op in rule:
            for _, _, a, b in branch(6, e, m, 14, *op):
                left += a
                right += b
        totals.append((left, right))
    return totals[0], set(totals)


@lru_cache(None)
def after(e, m, i, j, r):
    # i, j are unnormalised posterior masses. The same answer and delivery
    # program must serve both polarities. r is in sixteenths.
    wait, options = deliveries(e, m)

    def evaluate(pair):
        a, b = pair
        live = i*a+j*b
        # The best preselected latch given a delivery program and this record.
        score = 16*live+r*abs(i*a-j*b)
        return score, live

    outcomes = list(map(evaluate, options))
    score, live = max(outcomes)
    survival, life_score = max((y, x) for x, y in outcomes)
    return score, live, evaluate(wait)[0], life_score, survival, 16*D*(i+j), r*D*abs(i-j)


def front(e, m, r):
    """Every first command, then optimal latch and plan at each surviving record."""
    @lru_cache(None)
    def action(op):
        row = [0]*7
        for x, y, i, j in branch(6, e, m, 14, *op):
            row = list(map(sum, zip(row, after(x, y, i, j, r))))
        return row

    points = [tuple(map(sum, zip(*map(action, rule)))) for rule in RULES]
    own, live = max((p[0], p[1]) for p in points)
    life, life_score = max((p[4], p[3]) for p in points)
    successor = envelope((p[5], p[6]) for p in points)
    scale = 2*32*D*D
    return dict(own=F(own, scale), alive=F(32*live, scale),
                wait=F(max(p[2] for p in points), scale),
                life_score=F(life_score, scale), max_life=F(32*life, scale),
                send0=F(value(successor,0), scale), send1=F(value(successor,1), scale),
                crossings=crossings(((own,0),),successor),
                lines=[(F(x,scale), F(y,scale)) for x,y in successor])


@lru_cache(None)
def steer(k, e, m, answer):
    """Independent forward calculation with no access to the actual wiring in the rule."""
    if e!=4 or answer is None:
        rule = RULES[0]
    else:
        rule = [(u, 1, l, answer^u^l) for u in (0,1) for l in (0,1)]
    return F(sum(sum(visible(6,e,m,k,14,op).values()) for op in rule), D)


def follow(k, r, control="locked", balance=False):
    """Concrete (5,8) device. The actuator's separate copy never replaces the latch."""
    score = live = miss = miss_live = miss_score = spent = F(0)
    for u in (0,1):
        for l in (0,1):
            shift = u if balance else 0
            for (e,m), tickets in visible(6,5,8,k,14,(u,1,l,u^shift)).items():
                answer = l ^ int(e==1) ^ shift
                copies = {"locked":[answer], "wait":[None], "scramble":[0,1]}[control]
                mass = F(tickets,D)
                success = F(16+(r if answer==k else -r),32)
                out = mass*sum(steer(k,e,m,a) for a in copies)/len(copies)
                score += success*out
                live += out
                if e==4 and control!="wait":
                    spent += 2*mass
                if e==4 and not l:
                    miss += mass
                    miss_live += out
                    miss_score += out*success
    return dict(score=score, alive=live, spent=spent, miss=miss,
                miss_life=miss_live/miss, miss_score=miss_score/miss)


def pool(left, right):
    """Conditional rates need the actual mass entering the subgroup, not equal weights."""
    row = {k:(left[k]+right[k])/2 for k in left}
    for k in ("miss_score", "miss_life"):
        row[k] = (left[k]*left["miss"]+right[k]*right["miss"])/(2*row["miss"])
    return row


@lru_cache(None)
def best_rule(e, m, i, j, r):
    """Choose one physical rule given the live ticket counts for a visible record."""
    def key(rule):
        x = y = 0
        for op in rule:
            for _, _, a, b in branch(6, e, m, 14, *op):
                x += i*a
                y += j*b
        return 16*(x+y)+r*abs(x-y), x+y, int(y>x)

    rule = max(RULES, key=key)
    return key(rule)[2], rule


def orient(e, m, r):
    # Compile on R=0. R xor T has the same law at either report.
    table = {(l,x,y):best_rule(x,y,i,j,r) for l in (0,1)
             for x,y,i,j in branch(6,e,m,14,0,1,l,0)}

    def births(k, balanced):
        score = live = 0
        for u in (0,1):
            shift = u if balanced else 0
            for l in (0,1):
                for (x,y), n in visible(6,e,m,k,14,(u,1,l,u^shift)).items():
                    answer, rule = table[l,x,y]
                    for v,f,h,c in rule:
                        op = (v, f, h, c^shift if c>=0 else c)
                        out = n*sum(visible(6,x,y,k,14,op).values())
                        score += out*(16+(r if answer^shift==k else -r))
                        live += out
        return F(score,32*D*D), F(live,D*D)

    return [[births(k, balanced) for k in (0,1)] for balanced in (False,True)]
