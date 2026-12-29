"""An internal binary loop with two distinct sources of uncertainty.

The world supplies the hidden slot and updates the register. A separate analyst
can assign an aspect to the resulting event. The controller reads earlier Y only.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product

ROUTES = ("loop", "silent", "hold", "filtered")


def bits(p):
    p = F(p)
    if not 0 <= p <= 1:
        raise ValueError("probability")
    return ((0, 1-p), (1, p))


def register(route, old, y):
    return old if route == "hold" else y


def histories(p, share, route, old, command):
    """Complete pre-event state, event probability, effective result and record."""
    if route not in ROUTES:
        raise ValueError("route")
    m = old ^ command
    for (opened, a), (ticket, b) in product(bits(share), bits(p)):
        for flip, w in (bits(p) if opened else ((ticket, F(1)),)):
            if a*b*w:
                y = m if route == "filtered" else m ^ flip
                display = 0 if route == "silent" else y
                yield (opened, ticket), a*b*w, (y, display, register(route, old, y))


def channel(p, share, route, m):
    row = defaultdict(F)
    for _, mass, record in histories(p, share, route, m, 0):
        row[record] += mass
    return dict(row)


def measure(p, share, route):
    # Condition on both hidden variables BEFORE taking the variance. In this
    # symmetric example the result is independent of the current memory bit.
    groups = defaultdict(lambda: [F(0), F(0)])
    tap = F(0)
    for state, mass, (y, _, _) in histories(p, share, route, 0, 0):
        groups[state][y] += mass
        if state[1] == y:
            tap += mass
    openness = sum(4*a*b/(a+b) for a,b in groups.values())
    rising = [sum(w*y for (y,_,_),w in channel(p,share,route,m).items()) for m in (0,1)]
    control = abs(rising[1]-rising[0])
    feedback = abs(register(route,0,1)-register(route,0,0))
    return dict(openness=openness, control=control, feedback=feedback,
                score=openness*control*feedback, tap=tap)


def joint_step(p, share, route, old, command, effective):
    # Experience is a proposed interpretation of this event. Nothing in the
    # physical update or the observable policy can use the analyst's assignment.
    rows = defaultdict(F)
    for state, mass, record in histories(p,share,route,old,command):
        aspect = bool(state[0] and 0<p<1 and effective)
        rows[record,aspect] += mass
    return rows


def projected(steps, policy, horizon):
    out = defaultdict(F)

    def visit(old, node, path, mass):
        if len(path)==horizon:
            out[path] += mass
            return
        command = (policy >> node) & 1
        for (record, _),w in steps[old,command].items():
            y, _, new = record
            visit(new, 2*node+1+y, path+((command, *record),), mass*w)
    visit(0,0,(),F(1))
    return dict(out)


def tape(p, route, policy, horizon):
    # A separate implementation. Pick all disturbances before reading any inputs.
    out = defaultdict(F)
    for word in product((0,1), repeat=horizon):
        mass = p**sum(word)*(1-p)**(horizon-sum(word))
        if not mass:
            continue
        old, node, path = 0, 0, []
        for flip in word:
            command = (policy >> node) & 1
            y = old ^ command ^ (0 if route=="filtered" else flip)
            old = old if route=="hold" else y
            path.append((command,y,0 if route=="silent" else y,old))
            node = 2*node+1+y
        out[tuple(path)] += mass
    return dict(out)


def audit(p, share, route, horizon=3):
    key = measure(p,share,route)
    effective = route!="filtered" and key["control"] and key["feedback"]
    steps = {(old,u):joint_step(p,share,route,old,u,effective)
             for old,u in product((0,1), repeat=2)}
    for (old,u), row in steps.items():
        bare = defaultdict(F)
        for _,w,record in histories(p,share,route,old,u):
            bare[record] += w
        if sum(bare.values())!=1 or any(bare[x]!=row.get((x,False),0)+row.get((x,True),0)
                                       for x in bare):
            raise ArithmeticError("physical marginal")
        if sum(w for (_,flag),w in row.items() if flag)!=(share if key["score"] else 0):
            raise ArithmeticError("assignment")
    policies = 1 << (2**horizon-1)
    records = 0
    for policy in range(policies):
        observed = projected(steps,policy,horizon)
        if observed != tape(p,route,policy,horizon):
            raise ArithmeticError((p,share,route,policy))
        records += len(observed)
    return dict(key,policies=policies,records=records)
