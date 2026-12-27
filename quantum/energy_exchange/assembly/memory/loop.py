"""Future interventions on the collected spin. The next pulse has fresh motion."""
from math import cos, sin, pi
import numpy as np
from .sequence import archive, entropy

ZERO = np.array([0., 0., 1.])


def rotation(a):
    return np.array([[1., 0., 0.], [0., a.real, -a.imag], [0., a.imag, a.real]])


def spin(a, n):
    z = a**n
    return np.array([0., -z.imag, z.real])


def density(r):
    x, y, z = r
    return .5*np.array([[1+z, x-1j*y], [x+1j*y, 1-z]])


def intervene(key, n):
    data = archive("links.json")[key]
    target = data["even"][-1]
    obs = np.array([target["plain_count"], target["minus_count"]])
    pair = np.array([target["plain"]["total"], target["minus"]["total"]])
    # Operators in the physical spin basis. The pulse is fixed for both histories.
    X = np.array([[0., 1.], [1., 0.]])
    Y = np.array([[0., -1j], [1j, 0.]])
    Z = np.diag([1., -1.])
    plus = .5*(np.eye(2)+X)
    bases = [plus, np.eye(2)-plus]
    records, error = [], 0.
    for history in ("even", "odd"):
        s = data[history][-1]["decoded"]
        z = complex(s["real"], s["imag"])
        r = spin(z, n)
        initial = density(ZERO)
        # Tracing orbital outputs of a controlled unitary multiplies the X
        # off-diagonal by their inner product. Keep this explicit density check.
        for _ in range(n):
            initial = sum((1 if j == k else (z if j else z.conjugate()))*(b@initial@d)
                          for j, b in enumerate(bases) for k, d in enumerate(bases))
        error = max(error, np.linalg.norm(initial-density(r)))
        records.append(r)
    out = {}
    for mode, axis, theta in (("idle", Z, 0.), ("quadrature", Z, pi/2), ("dephased", Z, pi/2),
                              ("population", Y, pi/2), ("detuned", Z, .8*pi/2),
                              ("lost", X, 0.), ("flipped", Z, -pi/2)):
        U = cos(theta/2)*np.eye(2)-1j*sin(theta/2)*axis
        vals = []
        for r in records:
            state = density(r)
            if mode == "dephased":
                state = (state+Z@state@Z)/2
            if mode == "lost":
                state = .5*np.eye(2)
            rho = U@state@U.conj().T
            weights = np.array([np.trace(a@rho).real for a in bases])
            vals.append(dict(contact=weights@obs, pair=weights@pair, plus=weights[0]))
            error = max(error, abs(weights.sum()-1))
        out[mode] = dict(even=vals[0], odd=vals[1], gap=vals[0]["contact"]-vals[1]["contact"])
    return dict(**out, distance=.5*np.linalg.norm(records[0]-records[1]), error=error)


def flow(even, odd, n, v=1., fault=0., switch=0., start=.5):
    # Probability of entering alignment with H and probability of losing it.
    a = ((1+v)*even+(1-v)*odd)/4
    b = ((1-v)*even+(1+v)*odd)/4
    T = np.array([[1-a, b], [a, 1-b]])
    for q in (fault, switch):
        T = (1-q)*T+q*T[::-1]
    state = np.linalg.matrix_power(T, n)@np.array([1-start, start])
    acc = float(state[1]/state.sum())
    factor = (1-2*fault)*(1-2*switch)
    decay = factor*(1-a-b)
    bias = factor*(a-b)*.5
    pred = .5+(start-.5)*decay**n
    if decay != 1.:
        pred += bias*(1-decay**n)/(1-decay)
    return dict(accuracy=acc, information=1-entropy(acc), next=(1-acc)*a+acc*b,
                entropy=(1-acc)*entropy(2*a)/2+acc*entropy(2*b)/2, error=abs(acc-pred))


def visitor_statistics(r):
    # Conditional one-pulse statistics at fixed alignment probabilities.
    def value(observable, aligned):
        return r["aligned_"+observable if observable == "contact" else "aligned_pair"] if aligned else r[observable]
    return {k: [value(k, True), value(k, False)] for k in ("contact", "visitor_pair")}


def motion(data, acc, v=1.):
    totals = dict(contact=0., visitor_pair=0.)
    for matching, prob in ((True, acc), (False, 1-acc)):
        for visitor_matches in (True, False):
            a = (1+(1 if visitor_matches else -1)*v)/2
            for parity, p in (("even", a), ("odd", 1-a)):
                values = visitor_statistics(data[parity][-1])
                for k, pair in values.items():
                    totals[k] += .5*prob*p*pair[int(matching != visitor_matches)]
    return totals


def report(key):
    data = archive("swaps.json")[key]
    out, err = {}, 0.
    for read in ("raw", "decoded"):
        x, y = [data[k][-1][read] for k in ("even", "odd")]
        hist = {}
        for n in (0, 1, 16, 64, 128, 512, 1024, 4096):
            row = flow(x, y, n)
            err = max(err, row["error"])
            hist[str(n)] = dict(**row, **motion(data, row["accuracy"]))
        a = hist["1024"]["accuracy"]
        out[read] = dict(even=x, odd=y, history=hist,
                         after_flip=motion(data, 1-a), after_shuffle=motion(data, .5),
                         switched=flow(x, y, 1024, start=1-a),
                         visibility=flow(x, y, 1024, v=.9), fault=flow(x, y, 1024, fault=.0001),
                         dephased=flow(x, y, 1024, v=0.))
    return dict(**out, error=err, flags=["flow"] if err > 1e-10 else [])
