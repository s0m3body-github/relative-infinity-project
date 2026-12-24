"""Finite two-electron Coulomb collision, with singlet and triplet exchange and outgoing flux."""

from math import sqrt
import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import splu, LinearOperator, gmres
from scipy.special import spherical_jn, spherical_yn, kve
from .angular import coulomb, multipoles, sign
from .radial import Coulomb, HARTREE_EV


def channel_list(orbitals, L):
    return [
        (a, j)
        for a, o in enumerate(orbitals)
        for j in range(abs(L - o.l), L + o.l + 1)
        if (o.l + j - L) % 2 == 0
    ]


def boundary(l, k2, r):
    if k2 == 0:
        return -l / r, 0, 1, 0
    if k2 < 0:
        k = sqrt(-k2)
        x = k * r
        # sqrt(x) K_(l+1/2)(x) is the decaying reduced radial solution.
        deriv = k * ((l + 1) / x - kve(l + 1.5, x) / kve(l + 0.5, x))
        return deriv, 0, 1, 0
    k = sqrt(k2)
    x = k * r
    j = spherical_jn(l, x)
    y = spherical_yn(l, x)
    H = x * (j + 1j * y) / sqrt(k)
    dH = sqrt(k) * (
        j + 1j * y + x * (spherical_jn(l, x, True) + 1j * spherical_yn(l, x, True))
    )
    return dH / H, x * j / sqrt(k), H, sqrt(k) * (j + x * spherical_jn(l, x, True))


class InnerSystem:
    """Eliminate exterior radial nodes and solve the retained two-electron block directly."""

    def __init__(self, matrix, injection, nc, n, nr, factorize):
        indices = np.arange(nc * n).reshape(nc, n)
        self.inside = indices[:, :nr].ravel()
        self.outside = indices[:, nr:].ravel()
        self.injection = injection.ravel()
        self.inner = matrix[self.inside][:, self.inside].tocsc()
        if not len(self.outside):
            self.rhs = self.injection
            return
        self.coupling = matrix[self.inside][:, self.outside].tocsr()
        self.touch = np.flatnonzero(self.coupling.getnnz(axis=1))
        self.exterior = factorize(matrix[self.outside][:, self.outside].tocsc())
        boundary = self.coupling[self.touch]
        self.feedback = np.empty((len(self.touch), len(self.touch)), complex)
        for start in range(0, len(self.touch), 24):
            part = slice(start, start + 24)
            propagated = self.exterior.solve(boundary[part].T.toarray(order="F"))
            self.feedback[:, part] = boundary @ propagated
        incident = self.exterior.solve(self.injection[self.outside])
        self.rhs = self.injection[self.inside] - self.coupling @ incident

    def solve(self, exchange, pair_terms=(), cost=0.0, probes=None, perturbation=None,
              inner_solver=None):
        inner = self.inner.toarray(order="F")
        inner += exchange
        for i, u in pair_terms:
            for j, v in pair_terms:
                inner[i, j] += cost * np.outer(u, v)
        rhs = self.rhs
        if probes is not None:
            if perturbation is None:
                rhs = np.column_stack((rhs, probes))
            else:
                change = probes @ perturbation
                for start in range(0, len(inner), 64):
                    block = slice(start, start + 64)
                    inner[block] += change[block] @ probes.T
        if len(self.outside):
            inner[np.ix_(self.touch, self.touch)] -= self.feedback
        x = inner_solver(inner, rhs) if inner_solver is not None else linalg.solve(
            inner, rhs, assume_a="sym", overwrite_a=True, check_finite=False
        )
        if not len(self.outside):
            return x
        exterior_rhs = self.injection[self.outside]
        if x.ndim == 2:
            exterior_rhs = np.zeros((len(self.outside), x.shape[1]), complex)
            exterior_rhs[:, 0] = self.injection[self.outside]
        wave = np.empty((len(self.injection), *x.shape[1:]), dtype=complex)
        wave[self.inside] = x
        wave[self.outside] = self.exterior.solve(
            exterior_rhs - self.coupling.T @ x
        )
        return wave


def partial(
    grid,
    orbitals,
    energy,
    L,
    interaction=True,
    poisson=None,
    exchange=True,
    direct_exchange=False,
    factorize=splu,
    pair_1s_cost=0.0,
    excited_pair=None,
    pair_modes=(),
    pair_matrices=None,
    inner_solver=None,
    pair_probes=None,
):
    if inner_solver is not None and not (interaction and exchange and direct_exchange):
        raise ValueError("An inner solver requires the direct exchange calculation")
    if pair_1s_cost and (
        not np.isfinite(pair_1s_cost)
        or (L == 0 and not (interaction and exchange))
        or orbitals[0].l != 0
    ):
        raise ValueError("A finite 1s pair cost needs the interacting singlet exchange equation")
    pot = poisson if poisson is not None else Coulomb(grid, orbitals)
    channels = channel_list(orbitals, L)
    if excited_pair is not None:
        idx, singlet_cost, triplet_cost = excited_pair
        if not (0 < idx < len(orbitals) and orbitals[0].l == 0
                and np.isfinite((singlet_cost, triplet_cost)).all()
                and direct_exchange and interaction and exchange):
            raise ValueError("An excited pair needs two distinct orbitals and direct spin solves")
    if pair_probes is not None:
        pair_probes = np.asarray(pair_probes)
        if (pair_modes or pair_1s_cost or excited_pair is not None
                or not (direct_exchange and interaction and exchange)
                or pair_probes.ndim != 3 or pair_probes.shape[:2] != (2, len(channels)*pot.ncut)
                or pair_probes.shape[2] == 0 or not np.isrealobj(pair_probes)
                or not np.all(np.isfinite(pair_probes))):
            raise ValueError("Expected finite real pair projections for both exchange symmetries")
        n_pair = pair_probes.shape[2]
    elif pair_modes or pair_matrices is not None:
        if not (pair_modes and len(set(pair_modes)) == len(pair_modes)
                and all(0 < i < len(orbitals) and orbitals[i].l == L for i in pair_modes)
                and orbitals[0].l == 0 and not pair_1s_cost and excited_pair is None
                and direct_exchange and interaction and exchange):
            raise ValueError("Invalid pair-response subspace")
        n_pair = len(pair_modes)
    if pair_matrices is not None:
        pair_matrices = np.asarray(pair_matrices)
        if (pair_matrices.shape != (2, n_pair, n_pair)
                or not np.isrealobj(pair_matrices) or not np.all(np.isfinite(pair_matrices))
                or not np.array_equal(pair_matrices, pair_matrices.transpose(0, 2, 1))):
            raise ValueError("Expected two finite real symmetric pair interactions")
    pair_response = []
    n = len(grid.r)
    nc = len(channels)
    nr = pot.ncut
    E = orbitals[0].energy + energy / HARTREE_EV
    blocks = [[None] * nc for _ in range(nc)]
    R = grid.r[-1]
    w = grid.w
    uR = np.sqrt(w[-1])
    solutions = []
    injection = np.zeros((nc, n), complex)
    direct_first = np.zeros(nc, complex)
    ki = sqrt(2 * energy / HARTREE_EV)
    ji = grid.r * sqrt(ki) * spherical_jn(L, ki * grid.r)
    for c, (a, i) in enumerate(channels):
        o = orbitals[a]
        k2 = 2 * (E - o.energy)
        logder, j, h, dj = boundary(i, k2, R)
        solutions.append((j, h, k2))
        if c == 0:
            injection[c, -1] = (dj - logder * j) / (2 * uR)
        for d in range(c + 1):
            b, jp = channels[d]
            v = np.zeros(n)
            if interaction:
                for k in multipoles(o.l, i, orbitals[b].l, jp):
                    z = coulomb(o.l, i, orbitals[b].l, jp, L, k)
                    if z:
                        v += z * pot.field(a, b, k)
                if c == d:
                    v -= 1 / grid.r
            if d == 0 and k2 > 0:
                kf = sqrt(k2)
                jf = grid.r * sqrt(kf) * spherical_jn(i, kf * grid.r)
                direct_first[c] = -4j * np.dot(w * ji * jf, v)
            if c == d:
                diag = (v + i * (i + 1) / (2 * grid.r**2) + o.energy - E).astype(
                    complex
                )
                diag[-1] -= logder / (2 * w[-1])
                blocks[c][c] = grid.kinetic + sparse.diags(diag)
            elif np.any(v):
                blocks[c][d] = blocks[d][c] = sparse.diags(v)
    matrix = sparse.bmat(blocks, format="csc")
    factor = factorize(matrix)
    base = factor.solve(injection.ravel())
    if not interaction or not exchange:
        waves = [base, base]
        counts = [0, 0]
        methods = ["no-exchange", "no-exchange"]
    else:
        ex = np.zeros((nc, nr, nc, nr))
        # A harmless unit-Hartree addition on the exact null vectors of antisymmetrization.
        # The projected physical solution has no component on these vectors.
        projectors = {}
        for c, (a, i) in enumerate(channels):
            ua = orbitals[a].wave[:nr]
            ha = orbitals[a].hwave[:nr]
            if i not in projectors:
                projector = np.zeros((nr, nr))
                for o in orbitals:
                    if o.l == i:
                        projector += 0.5 * np.outer(o.wave[:nr], o.wave[:nr])
                projectors[i] = projector
            for d in range(c + 1):
                b, j = channels[d]
                ob = orbitals[b]
                ub = ob.wave[:nr]
                hb = ob.hwave[:nr]
                parity = sign(ob.l + j - L)
                m = ex[c, :, d, :]
                if orbitals[a].l == j and ob.l == i:
                    m += parity * (
                        np.outer(ub, ha)
                        + np.outer(hb, ua)
                        - (E + 0.5) * np.outer(ub, ua)
                    )
                radial = None
                for k in multipoles(orbitals[a].l, i, j, ob.l):
                    coeff = parity * coulomb(orbitals[a].l, i, j, ob.l, L, k)
                    if coeff:
                        if radial is None:
                            radial = np.outer(ub, ua)
                        m += coeff * radial * pot.kernel(k)[:nr, :]
                if d != c:
                    ex[d, :, c, :] = m.T
        # Only the channel-diagonal blocks carry a projector. Keep their original
        # values so both spin equations use the same sum as the dense construction.
        original_diagonals = [ex[c, :, c, :].copy() for c in range(nc)]
        short = ex.reshape(nc * nr, nc * nr)
        waves = []
        counts = []
        inner_system = (
            InnerSystem(matrix, injection, nc, n, nr, factorize)
            if direct_exchange
            else None
        )
        methods = []
        for spin_sign in (1, -1):
            if spin_sign == -1:
                ex *= -1
            for c, (_, i) in enumerate(channels):
                ex[c, :, c, :] = spin_sign * original_diagonals[c] + projectors[i]
            if pair_1s_cost and L == 0 and spin_sign == 1:
                # The symmetric 1s product contributes identically to direct and
                # exchanged matrix elements of B† V (1+P) B. The triplet vanishes.
                u = orbitals[0].wave[:nr]
                ex[0, :, 0, :] += (2 * pair_1s_cost) * np.outer(u, u)
            if direct_exchange:
                terms, cost = (), 0.0
                if excited_pair is not None and orbitals[idx].l == L:
                    cost = singlet_cost if spin_sign == 1 else triplet_cost
                    if cost:
                        # The normalized distinct-orbital pair has two equal
                        # terms. Its normalization cancels the spin symmetrizer's 2.
                        i = channels.index((0, L)) * nr
                        j = channels.index((idx, 0)) * nr
                        terms = ((slice(i, i + nr), orbitals[idx].wave[:nr]),
                                 (slice(j, j + nr), spin_sign * orbitals[0].wave[:nr]))
                if pair_probes is not None:
                    probes = pair_probes[len(waves)]
                elif pair_modes:
                    probes = np.zeros((nc * nr, len(pair_modes)))
                    i = channels.index((0, L)) * nr
                    for column, mode in enumerate(pair_modes):
                        j = channels.index((mode, 0)) * nr
                        probes[i:i + nr, column] = orbitals[mode].wave[:nr]
                        probes[j:j + nr, column] = spin_sign * orbitals[0].wave[:nr]
                if pair_modes or pair_probes is not None:
                    perturbation = None if pair_matrices is None else pair_matrices[len(waves)]
                    solution = inner_system.solve(short, probes=probes, perturbation=perturbation,
                                                  inner_solver=inner_solver)
                    if perturbation is None:
                        overlaps = probes.T @ solution[inner_system.inside]
                        ends = solution[n - 1::n, 1:] / uR
                        outgoing = np.zeros_like(ends)
                        for c, (_, h, k2) in enumerate(solutions):
                            if k2 > 0:
                                outgoing[c] = 2 * ends[c] / h
                        pair_response.append(dict(incident=overlaps[:, 0],
                                                  green=overlaps[:, 1:], outgoing=outgoing))
                        solution = solution[:, 0]
                    waves.append(solution)
                else:
                    waves.append(inner_system.solve(short, terms, cost, inner_solver=inner_solver))
                counts.append(0)
                methods.append("direct")
                continue

            def correction(x):
                inner = np.ascontiguousarray(x.reshape(nc, n)[:, :nr]).ravel()
                val = short @ np.ascontiguousarray(inner.real) + 1j * (
                    short @ np.ascontiguousarray(inner.imag)
                )
                y = np.zeros((nc, n), complex)
                y[:, :nr] = val.reshape(nc, nr)
                return factor.solve(y.ravel())

            operator = LinearOperator(
                (len(base), len(base)),
                matvec=lambda x: x + correction(x),
                dtype=complex,
            )
            method = "gmres"
            steps = []
            wave, flag = gmres(
                operator,
                base,
                x0=base,
                rtol=3e-11,
                atol=0,
                restart=80,
                maxiter=12,
                callback=steps.append,
                callback_type="pr_norm",
            )
            if flag:
                # Large pseudostate spaces can stagnate when the restarted solver
                # discards a slowly converging direction. Keep the requested residual.
                wave, flag = gmres(
                    operator,
                    base,
                    x0=wave,
                    rtol=3e-11,
                    atol=0,
                    restart=240,
                    maxiter=10,
                    callback=steps.append,
                    callback_type="pr_norm",
                )
                if flag:
                    if inner_system is None:
                        inner_system = InnerSystem(
                            matrix, injection, nc, n, nr, factorize
                        )
                    wave = inner_system.solve(short)
                    method = "direct-fallback"
            methods.append(method)
            waves.append(wave)
            counts.append(len(steps))
    S = np.zeros((2, nc), complex)
    for spin, wave in enumerate(waves):
        ends = wave.reshape(nc, n)[:, -1] / uR
        for c, (j, h, k2) in enumerate(solutions):
            if k2 > 0:
                S[spin, c] = 2 * (ends[c] - (j if c == 0 else 0)) / h
    return dict(
        channels=channels, S=S, born=direct_first, iterations=counts, methods=methods,
        **({"pair_response": pair_response} if pair_response else {})
    )
