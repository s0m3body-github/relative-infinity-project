"""Classical record logic with fixed propagation, projected spin blocks and a striker."""
from itertools import product
from math import sqrt
import numpy as np
from ..integrate import receiver
from . import game

TURN = 64
LAST = 12+34*TURN
H = (game.X+game.Z)/sqrt(2)


def record(a,b,f):
    # All products are controlled toggles into two blanks.
    return a^((1-a)&b&f),b^f^(a&b&f)


def post(bit,hop):
    # Carry the seven partner signs out and back. The local site L
    # supplies its own Z sign. Bit 1 is the negative parity.
    parity = 0
    for i in range(7):
        parity ^= (bit>>i)&1
    return parity,int(14*hop<=30)


def controls(bits,hop,restart=0,stale=False):
    a = b = 0
    present = 1
    for j in range(16):
        tick = 12+(2*j+1)*TURN
        # The neighbouring parity flags have already been aggregated.
        # Failures are physical records of X times its adjacent Z signs.
        miss = (bits>>j)&1
        if restart and j and j%restart==0:
            a = b = 0
        if not (stale and j%2):
            a,b = record(a,b,miss)
        present &= int(tick+14*hop<=tick+30)
    issued = present & (1^(a&b))
    return issued & int(LAST+30+32*hop<=LAST+100)


def judge(x,y,a,b,hop,speed):
    # Source labels and rates never reach this interaction. One blank is
    # toggled at the common receiver by the four delivered bits.
    arrived = int(LAST+101+32*hop<=LAST+208)
    flag = arrived & (1^a^b^(x&y))
    after = receiver.strike(flag,speed,.04)
    return int(after["target"]>.5)


def blocks(f):
    # On a corrected lane the outgoing spin copies the carrier's Z
    # occupation. Contract the two pointer outcomes before each return.
    # No posterior probability is injected into the carrier.
    loss = np.array([[1.,f],[f,1.]])
    results = []
    error = 0.
    for prev,x,z in product(range(2),repeat=3):
        start = np.outer(H[:,prev],H[:,prev])
        xmeter = np.diag(H[:,x])
        zmeter = np.diag(game.I[:,z])
        mid = H@((xmeter@start@xmeter)*loss)@H
        end = H@((zmeter@mid@zmeter)*loss)@H
        mass = float(np.trace(end))
        next_state = np.outer(H[:,z],H[:,z])
        miss = prev^x^z
        error = max(error,abs(mass-(1+(-1)**miss*f)/4),np.linalg.norm(end-mass*next_state))
        results.append([prev,x,z,miss,mass])
    # Keep two spins, read the third. The actual incoming phase is prev.
    game_states = []
    for prev in (0,1):
        rho = np.outer(H[:,prev],H[:,prev])
        for _ in range(2):
            emit = np.kron(game.I[:,0:1]@game.I[0:1],game.I[:,0:1])
            # Index order is carrier then emitted spin, append a copy.
            emit += np.kron(game.I[:,1:2]@game.I[1:2],game.I[:,1:2])
            d = len(rho)//2
            g = np.kron(emit,np.eye(d))
            u = np.kron(H,np.eye(d*2))
            rho = u@((g@rho@g.T)*np.kron(loss,np.ones((d*2,d*2))))@u
        for z in range(2):
            # The last read measures the carrier occupation. Restore
            # chronological order and apply the two known feedback phases.
            m = rho[4*z:4*z+4,4*z:4*z+4]
            m = m[np.ix_([0,2,1,3],[0,2,1,3])]
            adj = np.kron(game.Z if prev else game.I,game.Z if z else game.I)
            corrected = adj@m@adj
            error = max(error,abs(np.trace(corrected)-.5))
            game_states.append(2*corrected)
    ideal = (np.eye(4)+f*(np.kron(game.X,game.Z)+np.kron(game.Z,game.X))+
             f**2*np.kron(game.Y,game.Y))/4
    error = max(error,*(np.linalg.norm(x-ideal) for x in game_states))
    return dict(flags=[] if error<1e-10 else ["boundary"],error=float(error),
                weights=results,held=np.mean(game_states,axis=0).tolist())


def sweep(index):
    counts = np.zeros((4,17),int)
    for bits in range(index,1<<16,32):
        a,b = controls(bits,1),controls(bits,2)
        assert a==b==int(bits.bit_count()<=2)
        assert controls(bits,3)==0
        enabled = (1,a,controls(bits,1,8),controls(bits,1,stale=True))
        counts[:,bits.bit_count()] += enabled
    return dict(flags=[],counts=counts.tolist())


def messages(index):
    # Exhaust both raw outcomes and every assignment of seven signs at
    # each side of one training X pointer. Only received signs enter it.
    checked = 0
    for l,r,x,y,h in product(range(index,128,16),range(128),range(2),range(2),(1,2)):
        a,ap = post(l,h)
        b,bp = post(r,h)
        for out in (0,1):
            fail = (x^a)^out^(y^b)
            assert fail==(l.bit_count()+r.bit_count()+x+y+out)%2 and ap and bp
            checked += 1
    return dict(flags=[],words=checked)


def play(depth,hop,speed):
    _,f = game.travel(depth,"single")
    data = blocks(f)
    rate,prob,err = game.pointer(np.array(data["held"]))
    totals = [0.,0.]
    for x,y,a,b in product(range(2),repeat=4):
        for on in (0,1):
            # The sites use only their own settings and the common enable
            # delivered before those settings. Keep all outcomes.
            totals[on] += prob[x,y,a,b]*judge(x,y,on&a,on&b,hop,speed)/4
    expected = [.75,rate] if hop<=3 and speed==1. else [0.,0.]
    error = max(err,data["error"],max(abs(a-b) for a,b in zip(totals,expected)))
    assert LAST+101<LAST+100+64*hop
    return dict(flags=[] if error<1e-10 else ["target"],d=depth,hop=hop,v=speed,
                wins=list(map(float,totals)),error=float(error),blocks=data)


def distinct():
    # At common depth 3 compare possible futures at the same deadline.
    suffixes = [0,1,3,7]
    outcomes = [tuple(controls(((1<<j)-1)|(s<<3),1) for s in suffixes) for j in range(4)]
    return len(set(outcomes))
