"""Independent checks of results published in the Relative Infinity Project
https://github.com/s0m3body-github/relative-infinity-project (read at commit 0fe7672e)

Written from the statements and field equations in the project's documents, without importing
its code. Inputs transcribed from it: the matched clock angle, the Bancal et al. example state
with its settings, and the 'Pauli counterexample' state.
Author of the code: Claude (an AI model), so this is a machine check, not a human sign-off.

Needs Python 3.10+, numpy, scipy, sympy, mpmath. About 2 minutes in total.
    python independent_checks.py                 # everything
    python independent_checks.py clock onebit    # selected parts
Parts: clock signs onebit reversal photons detectors stations
"""
import itertools
import sys
import time
from fractions import Fraction as Fr
from math import exp, factorial

import numpy as np

B = (0, 1)


# ---------------------------------------------------------------- 1. clock
# i(d_t+d_x)u = m v - |v|^2 u ,  i(d_t-d_x)v = m u - |u|^2 v ,  m = 1 + eps cos(kx) cos(nu t)
# Clock reading: y = -(1/w) d_t arg(u+v) at the centre;  chi = amplitude of (y-1)/eps.
# Sidebands: a = a+ exp(-i nu t) + a- exp(i nu t), abar = conj(a-), and the same for b.
def cheb(n):
    k = np.arange(n + 1)
    x = np.cos(np.pi * k / n)
    c = np.ones(n + 1)
    c[0] = c[-1] = 2
    c *= (-1.0) ** k
    X = np.tile(x, (n + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1 / c) / (dX + np.eye(n + 1))
    D -= np.diag(D.sum(1))
    return D[::-1, ::-1], x[::-1]


def profile(a, x):
    s, w = np.sin(a), np.cos(a)
    D = 2 * s * s / (np.cosh(2 * s * x) + w)
    phi = np.arctan(np.tan(a / 2) * np.tanh(s * x))
    return np.sqrt(D) * np.cos(phi), np.sqrt(D) * np.sin(phi), D


def chi(a, nu, k, nel=24, n=18, decay=42.0):
    import scipy.sparse as sp
    import scipy.sparse.linalg as sl

    s, w = np.sin(a), np.cos(a)
    L = decay / s
    if nu >= 1 - w:
        return np.nan  # above the first radiation threshold
    kp, km = np.sqrt(1 - (w + nu) ** 2), np.sqrt(1 - (w - nu) ** 2)
    edges = L * np.linspace(0, 1, nel + 1) ** 1.6
    Dm, xi = cheb(n)
    N = n + 1
    M = np.zeros((4 * nel * N, 4 * nel * N), complex)
    r = np.zeros(4 * nel * N, complex)
    ix = lambda f, e, j: 4 * (e * N + j) + f
    row = 0
    for e in range(nel):
        h = edges[e + 1] - edges[e]
        x = edges[e] + h * (xi + 1) / 2
        A, Bb, Dn = profile(a, x)
        U, V, F = A + 1j * Bb, A - 1j * Bb, np.cos(k * x)
        for j in range(1, N):
            u, v, d, g = U[j], V[j], Dn[j], F[j] / 2
            cu, cv = np.conj(u), np.conj(v)
            eq = np.array(
                [
                    [1j * (d + w + nu), -1j * (1 - cv * u), 0, 1j * v * u],
                    [1j * (1 - cu * v), -1j * (d + w + nu), -1j * u * v, 0],
                    [0, -1j * cv * cu, -1j * (d + w - nu), 1j * (1 - v * cu)],
                    [1j * cu * cv, 0, -1j * (1 - u * cv), 1j * (d + w - nu)],
                ]
            )
            f0 = (-1j * g * v, 1j * g * u, 1j * g * cv, -1j * g * cu)
            for f in range(4):
                M[row, [ix(f, e, q) for q in range(N)]] += Dm[j] * 2 / h
                M[row, [ix(q, e, j) for q in range(4)]] -= eq[f]
                r[row] = f0[f]
                row += 1
        if e:
            for f in range(4):
                M[row, ix(f, e, 0)], M[row, ix(f, e - 1, N - 1)] = 1, -1
                row += 1
    for p, q in ((0, 1), (2, 3)):  # mirror symmetry u(-x) = v(x)
        M[row, ix(p, 0, 0)], M[row, ix(q, 0, 0)] = 1, -1
        row += 1
    e, j = nel - 1, N - 1  # decaying solutions at the far end
    M[row, ix(1, e, j)], M[row, ix(0, e, j)] = 1, -(w + nu - 1j * kp)
    M[row + 1, ix(3, e, j)], M[row + 1, ix(2, e, j)] = 1, -(w - nu + 1j * km)
    sol = sl.spsolve(sp.csc_matrix(M), r)
    return (nu * (sol[ix(0, 0, 0)] - sol[ix(2, 0, 0)]) / (profile(a, np.zeros(1))[0][0] * w)).real


def closed(a):
    """K, T, J as printed in clock_signs.md / clock_fourth.md."""
    import mpmath as mp

    mp.mp.dps = 30
    a = mp.mpf(a)
    s, w = mp.sin(a), mp.cos(a)
    P = mp.pi**2 / 3 - a**2
    N = w * P + 2 * a * s
    p = a**4 / 24 - mp.pi**2 * a**2 / 12 + 7 * mp.pi**4 / 360
    H = 3 * w * p + s * a * (mp.pi**2 - a**2) / 6

    def R(t):
        X = t * (2 * w + t)
        return t + (((1 + X) * mp.log1p(X) - X) / t if t > mp.mpf(10) ** -12 else t * (2 * w + t) ** 2 / 2)

    f = lambda y: (2 * s * s + 2 * y + w * w * y * y + mp.e**-y * (2 * w + 4 * w * y)) * R(mp.e**-y)
    F = 12 + 52 * w**2 + 3 * w + 2 * w * N + mp.quad(f, [0, 1, 3, 8, 20, 60])
    return -N / (8 * s * s * w), -F / (64 * s**6 * w), -H / (16 * s**4 * w)


A1, A2 = 0.6, 1.298774953837527682  # the project's matched pair


def clock():
    from scipy.optimize import brentq

    for a in (A1, 1.0, A2):
        print(f"  a={a:.4f}  |chi(nu,nu)-1| at nu=0.05, 0.1: {abs(chi(a,.05,.05)-1):.0e}, {abs(chi(a,.1,.1)-1):.0e}")
    for a in (A1, 0.85, 1.0, A2, 1.45):
        K, T, _ = map(float, closed(a))
        n, um = 9, min(0.30 * (1 - np.cos(a)) ** 2, 0.05)
        z = um * (1 + np.cos(np.pi * (np.arange(1, n + 1) - 0.5) / n)) / 2
        c = np.polynomial.polynomial.polyfit(z / um, [(chi(a, np.sqrt(q), 0.0) - 1) / q for q in z], n - 1)
        print(f"  a={a:.4f}  K formula {K:.7f} solver {c[0]:.7f}   T formula {T:.5f} solver {c[1]/um:.5f}")
    k1, k2 = closed(A1), closed(A2)
    dT, dJ = float(k2[1] - k1[1]), float(k2[2] - k1[2])
    print(f"  matched pair: dT={dT:.6f}  dJ={dJ:.6f}  predicted limiting slope sqrt(dJ/dT)={np.sqrt(dJ/dT):.6f}")
    ks, rs = (0.16, 0.12, 0.08), []
    for k in ks:
        rs.append(brentq(lambda r: chi(A2, r * k, k) - chi(A1, r * k, k), 0.2, 0.33, xtol=1e-9))
        print(f"  k={k}: the two clocks agree again at slope nu/k = {rs[-1]:.6f}")
    print(f"  extrapolated to k=0: {np.polyfit(np.array(ks)**2, rs, 2)[-1]:.6f}")


# ---------------------------------------------------------------- 2. signs
def signs():
    import sympy as sp

    a = sp.symbols("a", real=True)
    s, w = sp.sin(a), sp.cos(a)
    P = sp.pi**2 / 3 - a**2
    N = w * P + 2 * a * s
    p = a**4 / 24 - sp.pi**2 * a**2 / 12 + 7 * sp.pi**4 / 360
    L = -sp.diff(p, a)
    H = 3 * w * p + s * L
    F = sp.Function("F")(a)
    G = F - 4 * s**2 * H
    C = lambda j: j * w * N + s * sp.diff(N, a)
    D2, D4 = H * C(2) - s * N * sp.diff(H, a), G * C(4) - s * N * sp.diff(G, a)
    ident = {
        "N' = s(2-P)": sp.diff(N, a) - s * (2 - P),
        "H' = -2wL - s(3p-P/2)": sp.diff(H, a) + 2 * w * L + s * (3 * p - P / 2),
        "split of D2": D2 - (3 * w * p * C(2) + s * L * C(4) + s**2 * N * (3 * p - P / 2)),
        "3p-P/2 as a quadratic in P": 3 * p - P / 2 - (P**2 / 8 + (sp.pi**2 - 3) * P / 6 - sp.pi**4 / 90),
        "G' (terms in L cancel)": sp.diff(G, a) - (sp.diff(F, a) + 12 * s * (s**2 - 2 * w**2) * p - 2 * s**3 * P),
        "(J/K)' = -D2/(2 s^3 N^2)": sp.diff(H / (2 * s**2 * N), a) * 2 * s**3 * N**2 + D2,
        "((T-J)/K)' = -D4/(8 s^5 N^2)": sp.diff(G / (8 * s**4 * N), a) * 8 * s**5 * N**2 + D4,
    }
    for k, v in ident.items():
        print(f"  identity {k}: {'holds' if sp.simplify(sp.expand(v)) == 0 else 'FAILS'}")
    # the inequalities, on 4001 angles
    fn = {k: sp.lambdify(a, v, "numpy") for k, v in dict(P=P, N=N, p=p, H=H, dH=sp.diff(H, a), C4=C(4), D2=D2).items()}
    g = np.linspace(1e-6, np.pi / 2, 4001)
    v = {k: np.broadcast_to(f(g), g.shape).astype(float) for k, f in fn.items()}
    xg, wg = np.polynomial.legendre.leggauss(80)
    sv, wv = np.sin(g), np.cos(g)
    I, dI = np.zeros_like(g), np.zeros_like(g)
    for lo, hi in ((0, 2), (2, 6), (6, 14), (14, 40)):
        for xx, ww in zip(xg, wg):
            y = lo + (hi - lo) * (xx + 1) / 2
            q, t = ww * (hi - lo) / 2, np.exp(-y)
            X = t * (2 * wv + t)
            gg = np.where(X > 1e-4, (1 + X) * np.log1p(X) - X, X**2 / 2 - X**3 / 6 + X**4 / 12)
            R, W = t + gg / t, 2 * sv**2 + 2 * y + (wv * y) ** 2 + t * (2 * wv + 4 * wv * y)
            I += q * W * R
            dI += q * ((4 * sv * wv - 2 * sv * wv * y * y - sv * t * (2 + 4 * y)) * R - 2 * W * sv * np.log1p(X))
    Fv = 12 + 52 * wv**2 + 3 * wv + 2 * wv * v["N"] + I
    dF = -104 * wv * sv - 3 * sv - 2 * sv * v["N"] + 2 * wv * sv * (2 - v["P"]) + dI
    Gv, dG = Fv - 4 * sv**2 * v["H"], dF - 8 * sv * wv * v["H"] - 4 * sv**2 * v["dH"]
    print("  F' <= -s(78w+3+2N):", bool((dF <= -sv * (78 * wv + 3 + 2 * v["N"]) + 1e-9).all()),
          "  G' <= -s(6w+3/2+2N):", bool((dG <= -sv * (6 * wv + 1.5 + 2 * v["N"]) + 1e-9).all()))
    print(f"  smallest D2 {v['D2'].min():.3f} (project's lower bound 1.652), smallest D4 "
          f"{(Gv*v['C4']-sv*v['N']*dG).min():.3f} (49.393)")


# ---------------------------------------------------------------- 3. one bit of memory
def full_recall(v, c, n):
    p, q, f = (1 + v) / 2, (1 - v) / 2, (1 - c) / 2
    dist = [(Fr(1, 2), Fr(1, 2))]
    for i in range(n):
        new = []
        for a, b in dist:
            if i:
                a, b = a * (1 - f) + b * f, b * (1 - f) + a * f
            new += [(a * p, b * q), (a * q, b * p)]
        dist = new
    return sum(abs(a - b) for a, b in dist)


def hull(P):
    P = sorted(set(P))
    if len(P) < 3:
        return P

    def half(it):
        o = []
        for r in it:
            while len(o) > 1 and (o[-1][0] - o[-2][0]) * (r[1] - o[-2][1]) - (o[-1][1] - o[-2][1]) * (r[0] - o[-2][0]) <= 0:
                o.pop()
            o.append(r)
        return o

    return half(P)[:-1] + half(P[::-1])[:-1]


def one_bit(v, c, n):
    p, q, f, h = (1 + v) / 2, (1 - v) / 2, (1 - c) / 2, Fr(1, 2)
    S = [(Fr(0), Fr(0)), (h, h)]
    for i in range(n):
        out = []
        for x, y in S:
            if i:
                x, y = x * (1 - f) + y * f, y * (1 - f) + x * f
            for t in itertools.product(B, repeat=4):
                out.append((x * (p * t[3] + q * t[2]) + (h - x) * (p * t[1] + q * t[0]),
                            y * (q * t[3] + p * t[2]) + (h - y) * (q * t[1] + p * t[0])))
        S = hull(out)
    return max(2 * (a - b) for a, b in S)


def onebit(cases=40):
    rng = np.random.default_rng(3)
    good, Ns = 0, []
    while len(Ns) < cases:
        v = Fr(int(rng.integers(5, 95)), 100)
        cs = (1 + v * v) / 2
        c = cs + (1 - cs) * Fr(int(rng.integers(3, 100)), 100)
        N = next((n for n in range(1, 13) if full_recall(v, c, n) > v), None)
        if N:
            Ns.append(N)
            good += 2 * (one_bit(v, c, N) - v) == full_recall(v, c, N) - v
    print(f"  one bit captures exactly half of the first improvement in {good} of {cases} random cases (exact fractions, "
          f"first useful deadline {min(Ns)}-{max(Ns)})")
    print("  no gain at the claimed threshold c=(1+v^2)/2, up to 12 hints:",
          all(full_recall(v, (1 + v * v) / 2, n) == v for v in (Fr(1, 5), Fr(1, 2), Fr(7, 10), Fr(9, 10)) for n in (2, 6, 12)))


# ---------------------------------------------------------------- 4. device-specific reversal
def reversal(samples=3000):
    rng = np.random.default_rng(4)
    I2, X = np.eye(2), np.array([[0, 1], [1, 0]])
    Hd = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    CN = np.eye(4)[[0, 1, 3, 2]]
    SW = np.eye(4)[[0, 2, 1, 3]]
    U0 = np.kron(SW, I2) @ np.kron(I2, CN @ np.kron(Hd, I2))  # Bell pair, then swap one half with the message

    def cn(p, ctrl, tgt):
        p = p.copy()
        i = [slice(None)] * 7
        i[ctrl] = 1
        p[tuple(i)] = np.flip(p[tuple(i)], axis=tgt - (tgt > ctrl))
        return p

    dev = lambda p, V: np.einsum("mefngh,raynghd->raymefd", V.reshape((2,) * 6), p)

    def run(U, C, G):  # qubits: reference, probe, reply, message, two environment, decision
        p = np.zeros((2,) * 7, complex)
        for a in B:
            p[a, a, a ^ C, 0, 0, 0, 0] = 1 / np.sqrt(2)
        p = dev(cn(p, 2, 3), U)
        p = np.flip(p, 3) if G else p
        p = cn(cn(p, 3, 6), 1, 6)
        p = np.flip(p, 3) if G else p
        p = cn(cn(dev(p, U.conj().T), 2, 3), 1, 2)
        amp = np.einsum("ra,raymefd->ymefd", np.eye(2) / np.sqrt(2), p)
        return np.sum(abs(amp) ** 2), np.sum(abs(amp[:, 0, 0, 0]) ** 2)

    rest, F, err, je = [1, 2, 3, 5, 6, 7], [], 0, 0
    Z = np.kron(np.diag([1, -1]), np.eye(4))
    for t in range(samples):
        Q, R = np.linalg.qr(rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6)))
        W = np.eye(8, dtype=complex)
        W[np.ix_(rest, rest)] = Q * (np.diag(R) / abs(np.diag(R)))
        U = U0 @ W.conj().T  # same action on blank inputs for every sample
        K = U.conj().T @ Z @ U
        h = np.vdot(K[:, 4], np.kron(X, np.eye(4)) @ K[:, 0])
        f, j = run(U, t % 2, (t // 2) % 2)
        F.append(f)
        err, je = max(err, abs(f - (3 - h.real) / 4)), max(je, abs(j - 0.5))
    print(f"  {samples} devices with one forward action: probe fidelity {min(F):.3f}-{max(F):.3f}, "
          f"formula (3-Re h)/4 off by at most {err:.0e}, joint return 1/2 within {je:.0e}")
    for s in (1, -1):
        W = np.eye(8, dtype=complex)
        W[1, 1] = W[6, 6] = s
        print(f"  extreme device h={s:+d}: fidelity {run(U0 @ W.conj().T, 0, 0)[0]:.3f}")


# ---------------------------------------------------------------- 5. photon bound
def photons():
    def h2(x):
        x, y = np.clip(x, 1e-300, 1), np.clip(1 - x, 1e-300, 1)
        return -(x * np.log2(x) + y * np.log2(y))

    def low(d, c):
        s = []
        for r in sorted(zip(d, c)):
            while len(s) > 1 and (s[-1][0] - s[-2][0]) * (r[1] - s[-2][1]) - (s[-1][1] - s[-2][1]) * (r[0] - s[-2][0]) <= 0:
                s.pop()
            s.append(r)
        return np.array(s).T

    worst, m = 0, ((np.arange(65536)[:, None] >> np.arange(16)) & 1).astype(float)
    n1, n2 = np.divmod(np.arange(16), 4)
    for a, b in ((0.14, 0.125), (0.8, 0.3), (2.0, 0.5), (1.2, 1.0), (3.0, 2.0)):
        pa, pb = (np.array([exp(-u) * u**k / factorial(k) for k in range(4)]) for u in (a, b))
        P, Q = np.outer(pa / pa.sum(), pb / pb.sum()).ravel(), np.outer(pb / pb.sum(), pa / pa.sum()).ravel()
        p, q = m @ P, m @ Q
        th = [(0.0, 0.0)] + [(P[n1 - n2 >= k].sum(), Q[n1 - n2 >= k].sum()) for k in (1, 2, 3)]
        tp, tq = np.array(th).T
        for cost in (lambda p, q: (h2(p) + h2(q)) / 2, lambda p, q: p * (1 - p) + q * (1 - q)):
            g = np.linspace(0, (tp - tq).max() * 0.999, 200)
            worst = max(worst, abs(np.interp(g, *low(abs(p - q), cost(p, q))) - np.interp(g, *low(tp - tq, cost(tp, tq)))).max())
    print(f"  all 65,536 decision rules on counts 0-3, five pairs of means: threshold formula exact within {worst:.0e}")


# ---------------------------------------------------------------- 6. two-detector replay
def detectors():
    c = sn = np.sqrt(0.5)  # axes 45 degrees apart
    xg, wg = np.polynomial.legendre.leggauss(160)

    def band(s, t):  # areas with |a.u|<=s, |b.u|<=t, split by the sign of the product
        s, t = s[:, None], t[:, None]
        z, w = s * (xg + 1) / 2, s * wg / 2
        rho = np.sqrt(1 - z * z)
        ac = lambda v: np.arccos(np.clip((v - z * c) / (rho * sn), -1, 1))
        return (w * (ac(0 * t) - ac(t))).sum(1) / np.pi, (w * (ac(-t) - ac(0 * t))).sum(1) / np.pi

    n1, n2 = 500, 1000
    x1, w1 = np.polynomial.legendre.leggauss(n1)
    z, ph = (x1 + 1) / 2, (np.arange(n2) + 0.5) * np.pi / n2
    same = opp = 0.0
    for zi, wi in zip(z, w1 / 2):
        bu = zi * c + np.sqrt(1 - zi**2) * sn * np.cos(ph)
        S, T, pos = np.full(n2, zi), abs(bu), bu > 0
        Fp, Fm = band(S, T)
        Gp, Gm = band(S[:1], np.ones(1))
        same += 2 * wi / n2 * np.where(pos, Gp - Fp, Gm - Fm).sum()
        opp += 2 * wi / n2 * np.where(pos, Gm - Fm, Gp - Fp).sum()
    print(f"  at 45 degrees, without random numbers: selectors differ {same+opp:.5f}, sign product changes {opp:.5f}, "
          f"record changes {opp+same/2:.5f}")
    print("  project: record changes 0.28559 and 0.28524(22), sign product changes 0.13694")


# ---------------------------------------------------------------- 7. four stations
def stations(perturbed=2400, scan=4000):
    """Smallest signal a finite-speed hidden influence must leak, and a search for states that force more."""
    import scipy.sparse as sp
    from scipy.optimize import linprog

    uix = lambda *k: int("".join(map(str, k)), 2)
    nv = 256 + 128 + 1
    Eq = np.zeros((128, nv))
    for x, w, a, d, *r in itertools.product(B, repeat=8):
        j = uix(x, w, a, d, *r)
        for y in B:
            Eq[uix(x, y, w, a, r[y], d), j] += 1
            Eq[64 + uix(x, y, w, a, r[2 + y], d), j] += 1

    def P(x, y, z, w, a, b, c, d):
        v = np.zeros(nv)
        for r in itertools.product(B, repeat=4):
            if r[y] == b and r[2 + z] == c:
                v[uix(x, w, a, d, *r)] = 1
        return v

    rows, sid = [], 256
    for who in "AD":
        for s1, s2, s3 in itertools.product(B, repeat=3):
            cap = np.zeros(nv)
            cap[-1] = -1
            for o in itertools.product(B, repeat=3):
                if who == "A":
                    diff = sum(P(0, s1, s2, s3, a, *o) - P(1, s1, s2, s3, a, *o) for a in B)
                else:
                    diff = sum(P(s1, s2, s3, 0, *o, d) - P(s1, s2, s3, 1, *o, d) for d in B)
                for sg in (1, -1):
                    r = sg * diff
                    r[sid] = -1
                    rows.append(r)
                cap[sid] = 0.5
                sid += 1
            rows.append(cap)
    Au, Es = sp.csr_matrix(np.array(rows)), sp.csr_matrix(Eq)
    cost = np.zeros(nv)
    cost[-1] = 1

    def lp(b):
        for method in ("highs", "highs-ipm"):
            r = linprog(cost, A_ub=Au, b_ub=np.zeros(len(rows)), A_eq=Es, b_eq=b, bounds=(0, None), method=method)
            if r.fun is not None:
                return r.fun, r.eqlin.marginals
        return 0.0, None

    I2, Z, X = np.eye(2), np.diag([1.0, -1.0]), np.array([[0.0, 1.0], [1.0, 0.0]])
    sig = np.array([1.0, -1.0])
    combos = [(on, np.einsum("a,b,c->abc", *(sig**o for o in on))) for on in itertools.product(B, repeat=3)]
    ops = lambda ob: [np.stack([I2, *o]) for o in ob]

    def tables(psi, ob):
        T = psi.reshape((2,) * 4)
        C = np.einsum("abcd,ijkl,pai,qbj,rck,sdl->pqrs", T, T, *ops(ob), optimize=True)
        U, V = np.zeros((2,) * 6), np.zeros((2,) * 6)
        for (i, j, k), sg in combos:
            for x, y, w in itertools.product(B, repeat=3):
                U[x, y, w] += sg * C[(1 + x) * i, (1 + y) * j, 0, (1 + w) * k] / 8
                V[x, y, w] += sg * C[(1 + x) * i, 0, (1 + y) * j, (1 + w) * k] / 8
        return np.concatenate([U.ravel(), V.ravel()])

    def coefficients(l):
        lu, lv = l[:64].reshape((2,) * 6), l[64:].reshape((2,) * 6)
        M = np.zeros((3,) * 4)
        for (i, j, k), sg in combos:
            cu, cv = (np.einsum("xywabd,abd->xyw", q, sg) / 8 for q in (lu, lv))
            for x, y, w in itertools.product(B, repeat=3):
                M[(1 + x) * i, (1 + y) * j, 0, (1 + w) * k] += cu[x, y, w]
                M[(1 + x) * i, 0, (1 + y) * j, (1 + w) * k] += cv[x, y, w]
        return M

    def msign(K):
        e, v = np.linalg.eigh((K + K.T) / 2)
        return (v * np.where(e >= 0, 1.0, -1.0)) @ v.T

    def seesaw(M, ob):  # best state for fixed settings, then best settings one station at a time
        last = -9
        for _ in range(200):
            G = np.einsum("pqrs,pai,qbj,rck,sdl->abcdijkl", M, *ops(ob), optimize=True).reshape(16, 16)
            e, v = np.linalg.eigh((G + G.T) / 2)
            if e[-1] - last < 1e-12:
                break
            last, T = e[-1], v[:, -1].reshape((2,) * 4)
            for i in range(4):
                o = [q for q in range(4) if q != i]
                ex = "pqrs,abcd,ijkl," + ",".join("pqrs"[q] + "abcd"[q] + "ijkl"[q] for q in o)
                K = np.einsum(ex + "->" + "pqrs"[i] + "abcd"[i] + "ijkl"[i], M, T, T, *[ops(ob)[q] for q in o], optimize=True)
                ob[i] = (msign(K[1]), msign(K[2]))
        return v[:, -1], ob

    def climb(psi, ob):
        best = last = 0.0
        for it in range(60):
            d, l = lp(tables(psi, ob))
            best = max(best, d)
            if l is None or d < 1e-9 or (it > 2 and d - last < 1e-10):
                break
            last = d
            psi, ob = seesaw(coefficients(l), list(ob))
        return best

    def graph(E):
        p = np.ones((2,) * 4) / 4
        for k in itertools.product(B, repeat=4):
            p[k] *= (-1) ** sum(k[i] * k[j] for i, j in E)
        return p.ravel()

    r2 = np.sqrt(2)
    cluster = (graph(((0, 1), (1, 2), (2, 3))), [(X, Z), ((Z + X) / r2, (Z - X) / r2), (Z, X), (X, Z)])
    st = np.zeros(16)
    st[[0, 3, 5, 6, 8, 11, 13, 14]] = [17 / 60, 1 / 3, -1 / np.sqrt(8), 1 / 10, 1 / 4, -1 / 2, -1 / 3, 1 / 2]
    h, u = (Z + X) / r2, np.cos(4 * np.pi / 5) * Z - np.sin(4 * np.pi / 5) * X
    bancal = (st, [(-u @ X @ u.T, u @ Z @ u.T), (h, -X @ h @ X), (Z, -X), (-Z, -X)])
    cnt = np.array([-7, 0, 0, -7, -3, 0, 0, -3, -3, 0, 0, 2, 6, 1, -1, -6]) / np.sqrt(203)
    seeds = [cluster, bancal, (cnt, [(Z, X)] * 4)]
    target = (r2 - 1) / 4
    for name, sd, ref in zip(("linear cluster", "Bancal et al. example", "Pauli counterexample"), seeds, (target, 0.01258687, 149 / 1624)):
        print(f"  {name}: minimum forced signal {100*lp(tables(*sd))[0]:.4f} points (project {100*ref:.4f})")

    rng = np.random.default_rng(11)
    ax = [Z, (Z + X) / r2, X, (X - Z) / r2]
    allE = [E for r in range(3, 7) for E in itertools.combinations(itertools.combinations(range(4), 2), r)]
    for _ in range(scan):
        ob = [tuple(ax[i] for i in rng.choice(4, 2, replace=False)) for _ in range(4)]
        g = graph(allE[rng.integers(len(allE))])
        if lp(tables(g, ob))[0] > 1e-6:
            seeds.append((g, ob))
    print(f"  {len(seeds)-3} of {scan} random graph-state set-ups also force a signal and join the starting points")
    found = []
    for _ in range(perturbed):
        a, b = seeds[rng.integers(len(seeds))]
        e = rng.choice([0.03, 0.1, 0.2, 0.35, 0.6])
        psi = a + e * rng.normal(size=16) / 4
        ob = []
        for q in b:
            t = e * rng.normal(size=2)
            ob.append(tuple(np.array([[np.cos(v), -np.sin(v)], [np.sin(v), np.cos(v)]]) @ o
                            @ np.array([[np.cos(v), np.sin(v)], [-np.sin(v), np.cos(v)]]) for o, v in zip(q, t)))
        psi /= np.linalg.norm(psi)
        if lp(tables(psi, ob))[0] > 1e-7:
            found.append(climb(psi, ob))
    found = np.array(found)
    print(f"  {len(found)} climbs from perturbed starting points: best {100*found.max():.10f} points, "
          f"conjectured ceiling {100*target:.10f}; {int((found > target-1e-6).sum())} climbs reach it, "
          f"{int((found > target+1e-9).sum())} exceed it")


PARTS = dict(clock=clock, signs=signs, onebit=onebit, reversal=reversal, photons=photons, detectors=detectors, stations=stations)

if __name__ == "__main__":
    for name in sys.argv[1:] or PARTS:
        t = time.time()
        print(f"[{name}]")
        PARTS[name]()
        print(f"  ({time.time()-t:.0f} s)")
