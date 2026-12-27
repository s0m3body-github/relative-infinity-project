"""An internal record, a passive imitation and two raw physical ports."""
from fractions import Fraction as F
import numpy as np
from ..boundaries.port import wire

MODES = tuple(f"mix{i}" for i in range(5))+("constant", "fixed", "known", "blank", "common", "opposite")


def transit(u, v, length):
    """A byte is eight parallel binary lanes. Site gates use only XOR."""
    pack = lambda x: int.from_bytes(x.astype(np.uint8).tobytes(), "little")
    unpack = lambda z: np.frombuffer(z.to_bytes(len(u), "little"), dtype=np.uint8).astype(np.int64)
    wave = wire.World("through", length, 1)
    response = wire.circuit(wave, [(pack(u), pack(v))]+[wire.ZERO]*length)
    if any(pair != wire.ZERO for pair in response[:-1]):
        raise ValueError("premature signal")
    return tuple(map(unpack, response[-1]))


def readings(sent, source, imitation, h, cut, length):
    actual = source if cut else sent
    # A passive switch orients the two launches. The detector never sees h.
    return transit(np.where(h, actual, imitation), np.where(h, imitation, actual), length)


def decision(record, left, right, tie):
    a, b = record == left, record == right
    return np.where(a ^ b, b, tie).astype(np.int64)


def entropy(count):
    # Binary entropy, averaged over columns of an integer joint table.
    n = count.sum(axis=0)
    ok = n > 0
    z = count[:, ok].astype(float)
    p = z/n[ok]
    return -float(np.sum(z*np.log2(np.where(p > 0, p, 1)))/n.sum())


def table(bit, condition, weight):
    _, index = np.unique(condition, return_inverse=True)
    index = index.reshape(-1)
    t = np.bincount(2*index+bit, weights=weight, minlength=2*(int(index.max())+1))
    # Integer masses here are below 2**53.
    return t.astype(np.int64).reshape(-1, 2).T


def evaluate(b, mode):
    if mode not in MODES or not 0 <= b <= 8:
        raise ValueError((b, mode))
    k = 1 << b
    trial = np.arange(4*k*k, dtype=np.int64)
    h, tie = trial & 1, (trial >> 1) & 1
    q, w = (trial >> 2) % k, trial >> (2+b)
    if mode in ("fixed", "known"):
        q = q*0
    if mode in ("constant", "known"):
        w = w*0
    if mode == "opposite":
        w = q ^ int(b > 0)
    j = int(mode[3:]) if mode.startswith("mix") else 0
    weight = (4-j)+j*k*(q == w).astype(np.int64)
    record = q*0 if mode == "blank" else q
    args = (q, w, h, mode == "common", 4+2*(b % 4))
    a, d = readings(q, *args)
    left, right = readings(q ^ int(b > 0), *args)
    flags = []
    if not (np.all(np.where(h, d, a) == q) and np.all(np.where(h, a, d) == w)):
        flags.append("transport")
    action = decision(record, a, d, tie)
    sensory = a+k*d
    total = int(weight.sum())
    ratio = lambda mask: F(int(weight[mask].sum()), total)
    coincidence = ratio(q == w)
    correct = ratio(action == h)
    effect = ratio((a != left) | (d != right))
    rh = table(h, record, weight)
    yh = table(h, sensory, weight)
    both = table(h, sensory+k*k*record, weight)
    ah = table(h, action, weight)
    aq = table(action, q, weight)
    info = dict(internal=1-entropy(rh), sensory=1-entropy(yh), joint=1-entropy(both),
                answer=1-entropy(ah), word_answer=entropy(ah.sum(axis=0)[:, None])-entropy(aq),
                word_given_orientation=entropy(ah.T)-entropy(table(action, 2*q+h, weight)))
    # An external analyst, given the signal law, may optimize without the record.
    sensory_best = F(int(yh.max(axis=0).sum()), total)
    joint_best = F(int(both.max(axis=0).sum()), total)
    if not (np.all(aq[0] == aq[1]) and np.all(rh[0] == rh[1]) and not info["word_answer"]):
        flags.append("symmetry")
    if mode.startswith("mix"):
        c = F(j*k+4-j, 4*k)
        if (coincidence != c or not np.all(yh[0] == yh[1])
                or int(both.min(axis=0).sum())*2 != c*total or info["word_given_orientation"] > 1e-12):
            flags.append("mixture")
    if (correct != joint_best or correct != (F(1, 2) if mode == "blank" else 1-coincidence/2)
            or abs(info["joint"]-(0 if mode == "blank" else 1-coincidence)) > 1e-12
            or effect != int(b > 0 and mode != "common")):
        flags.append("answer")
    return dict(bits=b, mode=mode, samples=len(trial), mass=total, flags=flags, success=str(correct),
                collision=str(coincidence), sensory_best=str(sensory_best), joint_best=str(joint_best),
                info=info, intervention=int(effect), answers=ah.tolist(), changed=str(ratio(
                    decision(record, left, right, tie) != action)))
