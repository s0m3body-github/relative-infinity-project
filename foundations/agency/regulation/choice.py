"""An error latch that gates the influence of a new alternative."""
from fractions import Fraction as F
from math import cos, pi
import numpy as np

T = 12
SIZE = 1 << T
TAPES = np.arange(SIZE, dtype=np.int64)
POPS = np.array([s.bit_count() for s in range(SIZE)])
BLOCKS = (0, 1, 2, 3, 4, 6)
PHASES = (0., pi/3, pi/2, 2*pi/3, pi)


def target(period, start):
    """Bench only. Bit t is available to the comparator after action t."""
    value = out = 0
    for t in range(T):
        value ^= start ^ ((t//period) % 2 if period else 0)
        out |= value << t
    return out


def finite():
    state = np.arange(16, dtype=np.int64)
    word = np.zeros_like(state)
    for t in range(T):
        word |= (state >> 3) << t
        state = (5*state+1) % 16
    return word


def react(truth, left, right=0, *, mode="live", effective=None, openings=None):
    """Each lane is a separate trial. Only the bench reads truth to emit an error."""
    if mode not in ("live", "open", "shut", "no-reply", "no-return", "no-gate", "no-change"):
        raise ValueError(mode)
    m = d = e = a = errors_seen = gates = pulses = np.zeros_like(left)
    for t in range(T):
        gate = 1 if mode == "open" else 0 if mode == "shut" else e
        if openings is not None:
            gate = (openings >> t) & 1
        # The right station receives the enable and stores the last change.
        x = gate & (left >> t)
        y = 0 if mode == "no-gate" else gate & (right >> t)
        sent = d ^ y
        returned = 0 if mode == "no-return" else sent
        bit = m ^ x ^ returned
        if effective is not None:
            bit = m ^ d ^ ((effective >> t) & 1)
        a = a | (bit << t)
        pulses = pulses | ((bit ^ m ^ d) << t)
        gates = gates | (gate << t)
        # Comparison happens only once the outgoing action is committed.
        observed = bit ^ ((truth >> t) & 1)
        e = 0 if mode == "no-reply" else observed
        errors_seen = errors_seen | (e << t)
        new = bit ^ e
        d = 0 if mode == "no-change" else m ^ new
        m = new
    return dict(action=a, error=errors_seen, gates=gates, effective=pulses)


def mean_errors(actions, truth):
    return [F(int(np.count_nonzero(((actions ^ truth) >> t) & 1)), len(actions)) for t in range(T)]


def errors(truth, q):
    states = []
    m = d = 0
    p = F(0)
    for t in range(T):
        new = (truth >> t) & 1
        changed = new ^ m
        s = changed ^ d
        p = s+(1-2*s)*q*p
        states.append(p)
        d, m = changed, new
    return states


def score(a, truth):
    return F(int(T*len(a)-np.sum(POPS[a ^ truth])), T*len(a))


def deterministic(truth):
    # All action tables on three bits, with the same post-action update.
    scores = []
    for table in range(256):
        m = d = e = hits = 0
        for t in range(T):
            z = (table >> (m+2*d+4*e)) & 1
            e = z ^ ((truth >> t) & 1)
            hits += 1-e
            d, m = m ^ z ^ e, z ^ e
        scores.append(hits)
    return scores


def pair(index, cut):
    """Calculate all four probabilities from the two-qubit density matrix."""
    phase = PHASES[index]
    v = np.array([1., 0., 0., np.exp(1j*phase)])/2**.5
    rho = np.outer(v, v.conj())
    if cut:
        rho = np.diag(np.diag(rho))
    h = np.array([[1., 1.], [1., -1.]])/2**.5
    hh = np.kron(h, h)
    p = np.diag(hh@rho@hh.T).real.reshape(2, 2)
    return dict(odd=p[0, 1]+p[1, 0], ports=p.tolist(),
                left=p.sum(axis=1).tolist(), right=p.sum(axis=0).tolist())


def law(truth, p):
    """Sum over local messages at each step. Each prefix fixes m,d,e."""
    paths = {0: (0, 0, 0, 1.)}
    for t in range(T):
        nxt = {}
        for word, (m, d, e, mass) in paths.items():
            for x in (0, 1):
                for y in (0, 1):
                    bit = (m ^ (e & x)) ^ (d ^ (e & y))
                    w = word | (bit << t)
                    err = bit ^ ((truth >> t) & 1)
                    new = bit ^ err
                    total = nxt[w][-1] if w in nxt else 0.
                    nxt[w] = (new, m ^ new, err, total+mass*p[x][y])
        paths = nxt
    # Closed gates exclude many prefixes. Their complement still belongs
    # to the comparison alphabet with probability zero.
    result = np.zeros(SIZE)
    for word, state in paths.items():
        result[word] = state[-1]
    return result


def phase_case(block, start, index):
    truth = target(block, start)
    q = F(index, 4)
    a, b = [pair(index, cut) for cut in (False, True)]
    live, erased = [law(truth, r["ports"]) for r in (a, b)]
    # Independently weight every prerecorded raw alternative word.
    den = q.denominator
    num = q.numerator
    weights = np.array([num**s.bit_count()*(den-num)**(T-s.bit_count()) for s in range(SIZE)])
    actions = react(truth, TAPES)["action"]
    classical = np.bincount(actions, weights, minlength=SIZE)/den**T
    fair = np.bincount(actions, minlength=SIZE)/SIZE
    tv = lambda x, y: float(np.sum(abs(x-y))*.5)
    delta = max(tv(classical, live), tv(erased, fair))
    value = 1-sum(errors(truth, q))/T
    flags = []
    if (delta > 1e-11 or abs(a["odd"]-float(q)) > 1e-12 or abs(a["odd"]-(1-cos(PHASES[index]))/2) > 1e-12
            or max(abs(v-.5) for r in (a, b) for v in r["left"]+r["right"]) > 1e-12
            or abs(1-live@POPS[truth ^ TAPES]/T-float(value)) > 1e-12):
        flags.append("phase")
    return dict(block=block, start=start, phase=index, q=str(q), score=str(value), coherent=a, dephased=b,
                equivalent=delta, dephasing_tv=tv(live, erased), flags=flags)


def donor_counts(runs, truth):
    """Each donor opening word has its actual multiplicity, independent of recipient."""
    counts = np.zeros(SIZE, dtype=np.int64)
    gates, sizes = np.unique(runs["gates"], return_counts=True)
    for g, k in zip(gates, sizes):
        words = react(truth, TAPES, openings=int(g))["action"]
        counts += np.bincount(words, minlength=SIZE)*k
    return counts


def case(period, start):
    truth = target(period, start)
    flags = []
    live = react(truth, TAPES)
    actions = live["action"]
    probabilities = errors(truth, F(1, 2))
    if probabilities != mean_errors(actions, truth):
        flags.append("recurrence")
    alt = finite()
    # A reversible change of independent input coordinates sends (u,v) to
    # (u,u XOR v). Check each of 4096 effective words with two decompositions.
    for u in (TAPES >> 1, TAPES ^ 0xaaa):
        record = react(truth, u, u ^ TAPES)
        if any(np.any(record[k] != live[k]) for k in live):
            flags.append("ports")
    fair = np.bincount(actions, minlength=SIZE)
    hadamard = np.array([[1, 1], [1, -1]])/np.sqrt(2.)
    single = abs(hadamard[:, 0])**2
    measured = law(truth, [[single[0], 0.], [single[1], 0.]])
    coupled = law(truth, [[.25, .25], [.25, .25]])
    if max(np.sum(abs(z-fair/SIZE)) for z in (measured, coupled)) > 1e-11:
        flags.append("histories")
    donor = donor_counts(live, truth)
    if donor.sum() != SIZE**2 or any(F(int(donor@(((TAPES ^ truth) >> t) & 1)), SIZE**2) != p
                                     for t, p in enumerate(probabilities)):
        flags.append("donor")
    donor_tv = F(int(np.sum(abs(donor-fair*SIZE))), 2*SIZE**2)
    records = dict(deterministic=react(truth, TAPES, mode="shut")["action"],
                   finite=react(truth, alt)["action"], fresh=actions,
                   forced=react(truth, TAPES | (SIZE-1))["action"])
    records.update({mode: react(truth, TAPES, mode=mode)["action"] for mode in ("open", "no-reply")})
    disabled = {}
    for mode in ("no-change", "no-return", "no-gate"):
        # With one fair active input at least, the XOR remains fair.
        # The single effective word is sufficient for these marginal counts.
        words = react(truth, TAPES, right=0, mode=mode)["action"]
        disabled[mode] = dict(score=str(score(words, truth)),
                              tv=str(F(int(np.sum(abs(np.bincount(words, minlength=SIZE)-fair))), 2*SIZE)))
    # At fixed XOR, the right word is uniform. Removing its enable changes
    # the record iff at least one right event at an open gate was a one.
    changed_count = sum(SIZE-(SIZE >> int(g).bit_count()) for g in live["gates"])
    disabled["no-gate"]["paired"] = str(F(changed_count, SIZE**2))
    if not np.array_equal(react(truth, TAPES, effective=live["effective"])["action"], actions):
        flags.append("playback")
    persistence, post = [], []
    for t in range(T):
        other = react(truth, TAPES ^ (1 << t))
        a = actions ^ other["action"]
        hits = [int(((a >> j) & 1).sum()) for j in range(t, T)]
        p = probabilities[t-1] if t else F(0)
        if any(F(k, SIZE) != p/2**j for j, k in enumerate(hits)):
            flags.append("persistence")
        if np.any((live["gates"] ^ other["gates"]) != ((a << 1) & (SIZE-1))):
            flags.append("next")
        persistence.append(hits)
        changed = truth ^ (1 << t)
        replay = react(changed, TAPES, effective=live["effective"])
        actual = react(changed, TAPES)
        # An alternative forced into an upstream port is still combined with
        # the receiving gate. A recorded effective pulse bypasses that gate.
        raw = react(changed, TAPES >> 1, TAPES ^ (TAPES >> 1))
        if np.any(actual["action"] != raw["action"]):
            flags.append("raw")
        post.append(int(np.count_nonzero(replay["action"] != actual["action"])))
    p = float(POPS[live["gates"]].mean()/T)
    return dict(block=period, start=start, target=truth, rates=[str(x) for x in probabilities],
                scores={k: str(score(v, truth)) for k, v in records.items()}, tables=deterministic(truth),
                cuts=disabled, donor_tv=float(donor_tv), donor_exact=str(donor_tv), opening=p,
                persistent=[sum(row[1:]) for row in persistence], effects=persistence,
                post_replay=post, histories=int(np.count_nonzero(fair)), flags=flags)
