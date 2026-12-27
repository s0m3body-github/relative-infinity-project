"""An earlier record, a fixed exterior, then one noiseless local encounter."""
from fractions import Fraction as F
import numpy as np

from ..boundaries.port import marker, spacing, wire

H, R = 1024, 16
GUESSES = (F(1, 2), F(3, 5), F(3, 4), F(4, 5), F(8, 9), F(9, 10), F(1))
LABELS = {**{f"bit{i}": 2 for i in range(11)}, "parity": 2, "pair": 4,
          "triple": 8, "four": 16}


def label(seed, name):
    if name.startswith("bit"):
        return (seed >> int(name[3:])) & 1
    if name == "parity":
        return (seed ^ (seed >> 1)) & 1
    return seed % LABELS[name]


def lower(size, slots):
    """Either the next short world fails on the unmarked group, or mark one more."""
    return max(min(j, size-j+1) for j in range(1, min(slots, size)+1))


def flight(distance, freeze):
    """Test both source values. Copy gates move one site per tick."""
    def received(bit):
        sites = [bit]+[0]*distance
        for _ in range(freeze):
            sites = [0]+sites[:-1]
        return sites[-1]
    return received(0), received(1)


def acquired():
    # A previous through path locally delivers its retained first-layer bit.
    # This route transports given uncertainty. No probabilistic law is inferred.
    seen = []
    for bit in (0, 1):
        old = (bit, 0, 0)
        source = wire.World("through", 4, 1, (old, (0,)*3))
        port = wire.Terminal()
        drive, msg = port.react(source.incoming(), wire.ZERO)
        source.step(drive)
        seen.append(msg[0])
    return tuple(seen)


def sample(kind, name, chosen):
    q = marker.plan(H, R)
    words = spacing.book(q)
    groups = LABELS[name]
    members = [i for i in range(len(words)) if label(i, name) == chosen]
    # The builder receives one label. It cannot inspect the actual lane.
    prefix = spacing.plant(kind, H, q, [words[i] for i in members])
    pilots = [(sum((s & 1) << i for i, s in enumerate(row)),
               sum((s >> 1) << i for i, s in enumerate(row))) for row in zip(*words)]
    decisions = spacing.scan(spacing.packed_history(kind, prefix, pilots), pilots)
    full = (1 << len(words))-1
    incorrect = full ^ decisions.get((kind, H), 0)
    binary = sum(bits for (g, _), bits in decisions.items() if g != kind)
    counts = [0]*groups
    for i in range(len(words)):
        counts[label(i, name)] += (incorrect >> i) & 1
    flags = []
    targeted = sum(1 << i for i in members[:q.steps])
    if incorrect != targeted or binary != targeted:
        flags.append("first")
    tests = []
    for i in (members[0], members[q.steps-1], members[-1], members[0] ^ 2047):
        answer = spacing.solo(kind, prefix, words[i])
        if not (decisions.get(answer, 0) >> i) & 1:
            flags.append("scalar")
        tests.append([i, *answer])
    size = len(members)
    # A controller declaring a topology from the highest bit alone is a
    # competing policy for the binary task when a small group is exposed.
    blind = [sum(i >> 10 == g for i in members) for g in (0, 1)]
    return dict(kind=kind, label=name, chosen=chosen, size=size, slots=q.steps,
                counts=counts, lower=lower(size, q.steps), blind=blind,
                first=tests, flags=flags)


def score(g, a, b):
    # Rows are actual seeds in each class missed when the builder picks
    # the corresponding orientation of the record. Sum joint probabilities.
    def risk(channel):
        return sum(max(sum(p*x for p, x in zip(row, counts)) for counts in (a, b))
                   for row in channel)/2048
    symmetric = risk(((g, 1-g), (1-g, g)))
    known = 2*g-1
    erasure = risk(((known, 0), (0, known), (1-known, 1-known)))
    late = risk(((F(1), F(1)),))
    return dict(g=str(g), symmetric=str(symmetric), erasure=str(erasure), late=str(late),
                revealed=str(F(max(a+b), 1024)) if known else None, met=symmetric <= F(1, R))


def measure(v, phase):
    """Diagonalize the actual weighted density difference. Test a fixed basis too."""
    psi = np.array([[1., 0.], [v, np.exp(1j*phase)*np.sqrt(1-v*v)]])
    rho = np.array([np.outer(z, z.conj()) for z in psi])
    diff = (rho[0]-rho[1])/2
    eig, axis = np.linalg.eigh(diff)
    p = abs(psi@axis.conj())**2
    # Assign the best binary hypothesis separately for each outcome.
    return dict(channel=p.T.tolist(), success=p.max(axis=0).sum()/2,
                fixed=np.max(abs(psi)**2, axis=0).sum()/2,
                trace=(1+sum(abs(x) for x in eig))/2,
                overlap=abs(np.vdot(psi[0], psi[1])))


def quantum(n, d, phase, a, b):
    # Represent |overlap|^2 exactly to adjudicate the border independently.
    square = F(n, d)
    r = measure(float(square)**.5, phase)
    cost = sum(max(np.dot(p, c) for c in (a, b)) for p in r["channel"])/2048
    exact = 9*(1+float(1-square)**.5)/256
    flags = []
    if max(abs(cost-exact), abs(r["success"]-r["trace"]), abs(r["overlap"]**2-float(square)),
           abs(cost-72*r["success"]/1024)) > 2e-13 or r["fixed"] > r["success"]+1e-12:
        flags.append("discrimination")
    return dict(square=str(square), phase=phase, optimal=cost, fixed_error=72*r["fixed"]/1024,
                met=1-square <= F(7, 9)**2, flags=flags, **r)
