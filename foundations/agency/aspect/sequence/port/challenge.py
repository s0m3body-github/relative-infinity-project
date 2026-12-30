"""A delayed challenge, an alternative display, a trusted tap and paid renewals."""
from collections import Counter
from fractions import Fraction as F
import json
from math import comb, log2

from . import wire as w
from . import calendar as c
from .reverse import reverse_order
from .. import swap

A = c.A
D = 1-2*A
H = F(1, 2)
PARTS = [f"{direction}-{n}" for n in (1, 3, 5, 9, 15) for direction in ("forward", "back")]
PARTS += ["reset", "immediate", "delay", "late"]


def exact(n, schedule, command, gap):
    law = w.start(A, n)
    for r in schedule:
        law = w.move(law, A, r, command)
    for _ in range(gap):
        law = w.move(law, A, F(0), command)
    return (1+w.mean(law, A))/2


def bound(n, schedule, command):
    # Signed count measured along the first majority. Round on each bypass branch.
    scale = 1 << 112
    law = {s: int(p*scale) for s, p in w.start(A, n).items()}
    error = scale-sum(law.values())
    for rate in schedule:
        if rate == 1:
            law = {s+command: v for s, v in law.items()}
            continue
        nxt = Counter()
        for s, mass in law.items():
            top, bottom = c.kernel(s, rate)
            if command > 0 and rate:
                up = F(top, bottom)+rate
                top, bottom = up.numerator, up.denominator
            high, rem = divmod(mass*top, bottom)
            error += bool(rem)
            if high:
                nxt[s+1] += high
            if mass != high:
                nxt[s-1] += mass-high
        law = nxt
    value = sum((mass*w.z(A, s))//1 for s, mass in law.items())
    return F(value, scale), F(error+len(law), scale)


def traces(n, schedule, m, gap):
    genuine, display = Counter(), Counter()
    unseen = {-1: Counter(), 1: Counter()}
    error, witness = F(0), F(0)
    for command in (-1, 1):
        # Mimic is calibrated on a fixed schedule before the run. Its one stored sign
        # is high relative to M with probability p, including all hidden write paths.
        p = exact(n, schedule, command, 0)
        if exact(n, schedule, command, gap) != p:
            raise ArithmeticError("ordinary gap changed the posterior mean")
        law = w.start(A, n)
        for rate in (*schedule, *([F(0)]*gap)):
            law = w.move(law, A, rate, command)
        for latch in (-1, 1):
            # T and M determine command. No direct C channel to the receiver.
            for word in swap.words(m):
                bits = word if latch > 0 else word.translate(str.maketrans("01", "10"))
                simulated = swap.mass(A, 1-A, p, bits)/4
                true = sum(weight*swap.emit(A, 1-A, H, "1"*max(s, 0)+"0"*max(-s, 0), bits)
                           for s, weight in law.items())/4
                genuine[latch, command, word] = true
                display[latch, command, word] = simulated
                error += true*int((bits.count("1") > m//2) != (command == 1))
                unseen[command][word] += 2*true
                # True report before spoof. Independent of display's coin given the latch.
                plus = H+D*w.delta(A, n)/2
                witness += simulated*(1-plus if bits[0] == "1" else plus)
    if sum(genuine.values()) != 1 or sum(display.values()) != 1:
        raise ArithmeticError("mass")
    return dict(error=error, witness=witness, blind=swap.tv(*unseen.values()), spoof=swap.tv(genuine, display))


def reset(r, trials):
    # One normal emission, one opposing attempt, one ordinary read per independent birth.
    p, q = H+D*D/2, H+(1-r)*D*D/2
    return sum(comb(trials, k)*max(swap.like(p, trials, k), swap.like(q, trials, k))
               for k in range(trials+1))/2


def trial(part):
    if part == "reset":
        return {str(k): float(reset(F(1, 4), k)) for k in (1, 16, 64, 256, 1024)}
    if part in ("immediate", "delay", "late"):
        d = traces(3, (F(1, 4), 1, 0), 5, {"immediate": 0, "delay": 8, "late": 32}[part])
        return {k: str(v) for k, v in d.items()}
    mode, arg = part.split("-")
    n = int(arg)
    order = reverse_order(n, 12)
    if mode == "forward":
        order = order[::-1]
    weight = {-1: F(0), 1: F(0)}
    err = F(0)
    for phase in range(4):
        seq = tuple(int(j == phase) for j in order)
        for sign in (-1, 1):
            p, eps = bound(n, seq, sign)
            weight[sign] += p/4
            err += eps/4
    gain = w.delta(A, n)
    score = H+gain*(weight[1]-weight[-1])/2
    tap = H-D**2*gain*(weight[1]+weight[-1]-1)/2
    if err > F(1, 10**15):
        raise ArithmeticError("precision")
    error = float(1-score)
    return dict(accuracy=c.record(score, err), witness=c.record(tap, err),
                # Lower bound from the decoding error, exact only for symmetric errors.
                information_bits=1+error*log2(error)+(1-error)*log2(1-error),
                agree_high=float(weight[1]), oppose_high=float(weight[-1]))


if __name__ == "__main__":
    print(json.dumps({key: trial(key) for key in PARTS}, indent=2))
