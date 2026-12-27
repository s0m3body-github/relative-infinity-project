"""An explicit split environmental record and the local latch controlling release."""
from collections import defaultdict
from fractions import Fraction as F
import numpy as np
from . import choice as c

SQUARES = (F(0), F(1, 4), F(32, 81), F(1, 2), F(1))
LAMBDA = (F(0), F(1, 2), F(7, 9), F(1))


def receive(bit, distance, close):
    # A presence line accompanies the classical payload. The receiver can wait.
    line, latch = [bit]+[None]*distance, None
    for _ in range(close):
        line = [None]+line[:-1]
        if line[-1] is not None:
            latch = line[-1]
    return latch


def channel(p, distances, send=True):
    rows = defaultdict(lambda: np.zeros(2))
    for k in range(4):
        left = receive(k//2, distances[0], 4)
        right = receive((k % 2) if send else None, distances[1], 4)
        rows[left, right] += p[:, k]
    return [v.tolist() for v in rows.values()]


def measures(square, lam):
    v, w = np.sqrt(float(square)), float(lam)
    states = np.zeros((2, 8))
    states[:, 0] = np.sqrt((1+v)/2)
    states[:, 6:] = np.outer([1, -1], [w, np.sqrt(1-w*w)])*np.sqrt((1-v)/2)
    rho = np.einsum("bi,bj->bij", states, states)
    two = np.trace(rho.reshape(2, 4, 2, 4, 2), axis1=2, axis2=4)
    third = np.trace(rho.reshape(2, 4, 2, 4, 2), axis1=1, axis2=3)
    left = np.trace(two.reshape(2, 2, 2, 2, 2), axis1=2, axis2=4)
    right = np.trace(two.reshape(2, 2, 2, 2, 2), axis1=1, axis2=3)

    def distance(m):
        return float(np.sum(abs(np.linalg.eigvalsh(m[0]-m[1])))/2)

    h = np.array([[1., 1.], [1., -1.]])/np.sqrt(2.)
    x = np.kron(h, h)
    p = np.diagonal(x@two@x.T, axis1=1, axis2=2)
    z = np.diagonal(two, axis1=1, axis2=2)
    return dict(overlap=np.dot(*states), full=distance(rho), two=distance(two),
                left=distance(left), right=distance(right), third=distance(third),
                timely=channel(p, (1, 4)), late=channel(p, (1, 5)), withheld=channel(p, (1, 4), False),
                other_late=channel(p, (5, 1)), basis=channel(z, (1, 4)))


def safe(rate, square, lam):
    return (rate*lam)**2*(1-square) <= F(7, 9)**2


def record_test(i, j, prior):
    square, lam = SQUARES[i], LAMBDA[j]
    r = measures(square, lam)
    d = np.sqrt(float(1-square))
    flags = []
    if max(abs(r["overlap"]**2-float(square)), abs(r["full"]-d), abs(r["two"]-float(lam)*d),
           r["left"], r["right"], r["third"]) > 1e-12:
        flags.append("distinguishability")
    risks = {}
    for key in ("timely", "late", "withheld", "other_late", "basis"):
        weights = np.array(r[key])
        expected = 9*(1+(r["two"] if key == "timely" else 0))/256
        if np.max(abs(weights.sum(axis=0)-1)) > 1e-12:
            flags.append("normalization")
        # Score the actual misdeclarations for both kinds of label at both ports.
        values = []
        for kind in ("arms", "through"):
            for name in ("bit0", "parity"):
                errors = [prior[f"{kind}-{name}-{b}"]["counts"] for b in (0, 1)]
                cost = (weights@np.array(errors).T).max(axis=1).sum()/2048
                if abs(cost-expected) > 1e-13:
                    flags.append([key, kind, name])
                values.append(cost)
        risks[key] = values
    return dict(square=str(square), lam=str(lam), flags=flags, risks=risks, readings=r,
                timely_safe=safe(F(1), square, lam))


def release(period, start):
    truth = c.target(period, start)
    live = c.react(truth, c.TAPES)
    # A borrowed error goes to the release latch and its one-step delay
    # goes to the action gate. Use all donor words for a paired cut test.
    # Independence in the mean comparison uses their full multiplicities.
    donor = live["error"][::-1]
    borrowed = c.react(truth, c.TAPES, openings=donor << 1)
    rates, active, severed, flags = [], [], [], []
    for t in range(c.T):
        p = F(int(((live["error"] >> t) & 1).sum()), c.SIZE)
        if p != F(int(((donor >> t) & 1).sum()), c.SIZE):
            flags.append("donor mean")
        rates.append(str(p))
        changed = c.TAPES ^ (1 << t)
        actual = c.react(truth, changed)
        cut = c.react(truth, changed, openings=donor << 1)
        effect = live["error"] ^ actual["error"]
        active.append([int(((effect >> i) & 1).sum()) for i in range(t, c.T)])
        # Only the donor controls release. Also test recipient action persistence.
        diff = borrowed["action"] ^ cut["action"]
        severed.append([int(((diff >> i) & 1).sum()) for i in range(t+1, c.T)])
        if np.any(diff != ((donor << 1) & (1 << t))) or any(severed[-1]):
            flags.append("cut")
    return dict(block=period, start=start, flags=flags, error=rates, active=active, borrowed=severed)
