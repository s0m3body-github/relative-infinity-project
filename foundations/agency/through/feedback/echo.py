"""Clocked receiver with an additional route hidden by periodic calibration."""
from cmath import exp
from collections import deque
from math import cos,pi


def actor(bits,history,initial=0,request=0,mode="live",replay=None,sealed=None,fault=None):
    """Four ticks per decision. The controller sees only its state and its inbox."""
    line = deque(history)
    route,task,sent = [],[],[]
    for i,innovation in enumerate(bits):
        # Tick 1. Request traverses the first link, leaving a retained copy.
        received = request ^ (fault==("request",i))
        # Tick 2. New bit enters at the other station. Send the reply back.
        source = innovation if sealed is None else sealed[i]
        reply = received ^ source
        sent.append(reply)
        inbox = (reply if replay is None else replay[i]) ^ (fault==("return",i))
        if mode=="bypass":
            inbox = request ^ innovation   # additional local route, charged separately
        # Tick 3. Use only a local record to choose the first operand.
        next_order = inbox ^ line.popleft()
        line.append(inbox ^ request)
        if mode=="disabled":
            next_order = request
        cells = [initial,initial]
        cells[next_order] ^= 1
        route.append(cells[0] ^ initial ^ 1)
        # Tick 4. Visit the other cell and supply the next request.
        cells[1-next_order] ^= 1
        task.append(cells[0]&cells[1])
        request = next_order
    return dict(route=route,task=task,sent=sent)


def compare(initial,request):
    # Matched periodic prehistory, intervention on one launch or either link.
    prior = [i%2 for i in range(20)]
    base = prior*3
    changed = base.copy()
    changed[7] ^= 1
    replay = actor(base,prior,initial,request)["sent"]
    def run(bits,kind,arm=None):
        return actor(bits,prior,initial,request,mode=kind,fault=arm,
                     replay=replay if kind=="replay" else None,
                     sealed=bits if kind=="sealed" else None)
    def distance(x,y):
        return sum(a!=b for a,b in zip(x,y))
    out = dict(changes=[],answers_changed=[],request=[],reply=[],pattern=[])
    for kind in ("live","replay","bypass","sealed","disabled"):
        r = run(base,kind)
        v = run(changed,kind)
        out["changes"].append(distance(r["route"],v["route"]))
        out["answers_changed"].append(distance(r["task"],v["task"]))
        out["pattern"].append([i for i,(a,b) in enumerate(zip(r["route"],v["route"])) if a!=b])
        for key,link in (("request","request"),("reply","return")):
            out[key].append(distance(r["route"],run(base,kind,(link,7))["route"]))
    return out


def polynomial(dc):
    """Real FIR polynomial, paired conjugate zeros. Normalize by absolute tap sum."""
    taps = [1.,-1.] if dc else [1.]
    for f in range(1,6):
        result = [0.]*(len(taps)+2)
        for k,x in enumerate(taps):
            result[k] += x
            result[k+1] -= 2*x*cos(2*pi*f/20)
            result[k+2] += x
        taps = result
    return [x/sum(map(abs,taps)) for x in taps]


def gain(taps,hz):
    return abs(sum(x*exp(-2j*pi*k*hz/20) for k,x in enumerate(taps)))


def scan(index):
    bad = [0,0,0]
    history = [i%2 for i in range(20)]
    for x in range(index<<15,(index+1)<<15):
        bits = [(x>>i)&1 for i in range(20)]
        cyc = actor(bits,bits)
        trial = actor(bits,history)
        bad[0] += int(any(cyc["route"]))
        prev = 0
        word = 0
        for i,b in enumerate(trial["route"]):
            word |= (prev^b^history[i])<<i
            prev = b
        bad[1] += int(x!=word)
        bad[2] += int(cyc["task"]!=trial["task"] or not all(trial["task"]))
    return dict(flags=[j for j,n in enumerate(bad) if n],words=1<<15,bad=bad)


def analog(i):
    if i<4:
        trial = compare(*divmod(i,2))
        if (trial["changes"]!=[20,0,20,20,0] or trial["request"]!=[20,0,0,20,0]
                or trial["reply"]!=[20,5,0,20,0] or any(trial["answers_changed"])):
            return dict(flags=["route"],trial=trial)
        return dict(flags=[],trial=trial)
    taps = [[.5]+[0]*19+[-.5],polynomial(False),polynomial(True)][i-4]
    on = [gain(taps,hz) for hz in range(1,6)]
    other = [gain(taps,hz) for hz in (0,.5,5.5,9.5,10)]
    return dict(flags=["frequency"] if max(on)>1e-12 or max(other)<.9 else [],
                order=len(taps)-1,calibrated=on,other=other)


def interruption(i):
    """Cross-check a 60-step failed forecast against 512-step impulse tails."""
    d = i+1
    seq = [(k%7)<3 for k in range(512)]
    initial = seq[-d:]
    tape = actor(seq,initial)["sent"]
    response = {}
    flags = []
    for mode,replay in (("live",None),("severed",tape)):
        base = actor(seq,initial,replay=replay)
        fault = actor(seq,initial,replay=replay,fault=("return",7))
        observed = [j-7 for j,(x,y) in enumerate(zip(base["route"],fault["route"])) if x!=y]
        predicted = (list(range(d)) if mode=="live" else
                     [j for j in range(len(seq)-7) if j%(d+1) in (0,d)])
        if observed!=predicted or base["task"]!=fault["task"]:
            flags.append(mode)
        response[mode] = [len(observed),observed[:6]]
    return dict(flags=flags,delay=d,**response)
