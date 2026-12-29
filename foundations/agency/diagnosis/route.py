"""Plan using closed symbol probabilities. Replay with contacts, pulses and bit transfers."""
from fractions import Fraction as F
from functools import lru_cache

from ..calibration.lag import pair, excess
from ..calibration.policy import kernel, TEST, REST, mix
from ..calibration.reset import B, HALF, deployment
from ..reliance.channel import CORRECT

CAUSES = ("I", "E")


def fidelity(u, fault, protect):
    if protect == "-" or fault == protect:
        return CORRECT
    return HALF + (CORRECT-HALF)*u*u


def relay(u, fault, protect):
    """Propagate the correctness bit. Errors can repair a wrong answer too."""
    good, bad = CORRECT, 1-CORRECT
    if protect != "-":
        for stage in ("I", "I", "E"):
            if stage == fault and stage != protect:
                flip = (1-u if stage == "I" else 1-u*u)/2
                good, bad = (1-flip)*good+flip*bad, flip*good+(1-flip)*bad
    return good


@lru_cache(None)
def table(mode, u, step, sense, preset=False):
    """Joint masses (fixed, redraw) conditional on each fault. First command positive."""
    rules = (sense,)*len(kernel(TEST, 0, True, mode))
    i = pair(mode, u, step, True, 0, rules, preset)
    e = pair(mode, u, step, False, 0, rules, preset)
    return {k: i[k]+e[k] for k in i}


def algebra(mode, u, step, sense):
    def stats(x, y, z):
        return F(z, REST), F(x-y, x+y)
    out = {}
    for i, left in kernel(TEST, 0, True, mode):
        m, s = stats(*left)
        for j, right in kernel(TEST, sense, True, mode):
            n, t = stats(*right)
            a = m*n/2
            out[i+j] = (a*(1+s*t*u**2), a, a*(1+s*t*u**(2*step)), a)
    return out


def weights(row, prior, u, protect):
    x, y, z, w = row
    i = prior*fidelity(u, "I", protect)
    e = (1-prior)*fidelity(u, "E", protect)
    return i*x+e*z, i*y+e*w


@lru_cache(None)
def execution(h, p):
    score = deployment(h, p)
    return (score[0]+score[1])/2, score[2]


def branch(row, prior, u, protect, h):
    fixed, redraw = weights(row, prior, u, protect)
    p = fixed/(fixed+redraw)
    a, b = execution(h, p)
    return fixed*a+redraw*b, (protect, p)


def policy(tables, h, prior, u, menu, release):
    """After first letter choose lag and command. After second install one sleeve."""
    def option(first, step, sense):
        rest = h + int(release and step == 1)
        total = F(0)
        code = {}
        for key, row in tables[step, sense].items():
            if key[0] != first:
                continue
            gain, code[key[1]] = max((branch(row, prior, u, v, rest) for v in menu),
                                      key=lambda z: z[0])
            total += gain
        return B**(h+3-rest)*total, (step, sense, code)
    letters = sorted({key[0] for key in tables[1, 0]})
    choices = {s: [option(s, *k) for k in tables] for s in letters}
    def best(s, lag):
        return max((z for z in choices[s] if not lag or z[1][0] == lag), key=lambda z: z[0])
    near, far, adapt = (sum(best(s, lag)[0] for s in letters) for lag in (1, 2, 0))
    return dict(near=near, far=far, fixed=max(near, far), adapt=adapt,
                program={s: best(s, 0)[1] for s in letters})


def replay(mode, u, h, code, release, preset):
    """Return scores under I and E. Commands and placement read only local symbols."""
    out = []
    for pos, fault in enumerate(CAUSES):
        score = alive = load = F(0)
        for s, (step, sense, local) in code.items():
            n = h+int(release and step == 1)
            for j, (protect, p) in local.items():
                row = table(mode, u, step, sense, preset)[s+j]
                x, y = row[2*pos:2*pos+2]
                a, b = execution(n, p)
                live = B**(h+3-n)*(x*a+y*b)
                alive += live
                score += live*relay(u, fault, protect)
                load += (x+y)*B**step
        out.append((score, alive, 1+load))
    return out


def experiment(mode, u, h, prior):
    tables = {}
    for step in (1, 2):
        for sense in (0, 1):
            t = algebra(mode, u, step, sense)
            if t != table(mode, u, step, sense) or t != table(mode, u, step, sense, True):
                raise ArithmeticError("source mismatch")
            tables[step, sense] = t
    accuracy = [sum(max(prior*(a+b), (1-prior)*(c+d))
                    for a, b, c, d in tables[step, 0].values()) for step in (1, 2)]
    out = dict(fault_accuracy=accuracy, no_test=mix(deployment(h+3, HALF), HALF))
    for label, menu, release in (("bare", ("-",), False), ("sleeve", CAUSES, False),
                                 ("release", CAUSES, True)):
        r = policy(tables, h, prior, u, menu, release)
        if label != "bare":
            r["blind"] = max(policy(tables, h, prior, u, (v,), release)["adapt"]
                             for v in CAUSES)
        r["replay"] = replay(mode, u, h, r["program"], release, False)
        if r["replay"] != replay(mode, u, h, r["program"], release, True):
            raise ArithmeticError("prewritten tickets")
        i, e = r["replay"]
        if prior*i[0]+(1-prior)*e[0] != r["adapt"]:
            raise ArithmeticError("controller")
        r["loads"] = prior*i[2]+(1-prior)*e[2]
        r["idle"] = "".join(s for s, row in r["program"].items() if row[0] == 2)
        out[label] = r
    return out


@lru_cache(None)
def scalar(h, p):
    return B**h + excess(h, p)


def check_values(h, u, prior, mode, release):
    """Independent value check by unnormalized excess and both physical commands."""
    letters = [s for s, _ in kernel(TEST, 0, True, mode)]
    sums = {}
    for step in (1, 2):
        n = h+int(release and step == 1)
        for first in letters:
            def trial(sense):
                score = F(0)
                for key, row in table(mode, u, step, sense).items():
                    if key[0] == first:
                        def value(v):
                            x, y = weights(row, prior, u, v)
                            return (x+y)*scalar(n, x/(x+y))
                        score += max(map(value, CAUSES))
                return score*B**(h+3-n)
            sums[first, step] = max(trial(0), trial(1))
    return sum(max(sums[s, 1], sums[s, 2]) for s in letters)
