"""Linearize the Newtonian forces of ten moving bodies about a dated JPL ephemeris."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from jplephem.spk import SPK

from gravity.orbits.mercury.ranges import DAY, epv, masses
from .light import J2000

BODIES = (10, 1, 2, 3, 4, 5, 6, 7, 8, 9)
SAT = BODIES.index(6)
EARTH = BODIES.index(3)
EPOCH = 2556.5  # 2007 January 1, 00:00 TDB, days since J2000
COLS = (
    "SatX",
    "SatY",
    "SatZ",
    "SatVX",
    "SatVY",
    "SatVZ",
    "EarthX",
    "EarthY",
    "EarthZ",
    "EarthVX",
    "EarthVY",
    "EarthVZ",
    "lambda27",
    "solar_GM_1e-10",
    "galactic_Q27",
)
N = len(BODIES)
NC = len(COLS)


def force_tables(kernel, grid):
    with SPK.open(kernel) as ep:
        positions = np.stack([epv(ep, b, J2000, grid).T for b in BODIES], axis=1)
    mu = masses(kernel.stem)
    mu[3] = mu[399] + mu[301]
    gm = np.array([mu[b] * DAY**2 for b in BODIES])
    centre = np.einsum("tix,i->tx", positions, gm / gm.sum())
    rel = positions - centre[:, None]
    jac = np.zeros((len(grid), N, 3, N, 3))
    forcing = np.zeros((len(grid), N, 3, 3))
    for i in range(N):
        for j in range(N):
            if i == j:
                continue
            d = positions[:, j] - positions[:, i]
            radius = np.linalg.norm(d, axis=1)
            n = d / radius[:, None]
            block = (gm[j] / radius**3)[:, None, None] * (
                np.eye(3) - 3 * n[:, :, None] * n[:, None, :]
            )
            jac[:, i, :, j] = block
            jac[:, i, :, i] -= block
            if j == 0:
                forcing[:, i, :, 1] = 1e-10 * gm[j] * d / radius[:, None] ** 3
    forcing[:, :, :, 0] = -1e-27 * DAY**2 * rel
    ra, dec = np.deg2rad([266.405, -28.936])
    direction = np.array(
        [np.cos(ra) * np.cos(dec), np.sin(ra) * np.cos(dec), np.sin(dec)]
    )
    forcing[:, :, :, 2] = (
        1e-27 * DAY**2 * (rel @ direction[:, None] * direction - rel / 3)
    )
    return jac.reshape(-1, 3 * N, 3 * N), forcing.reshape(-1, 3 * N, 3)


def orbit_response(kernel, epochs, step=4):
    dates, rev = np.unique(epochs, return_inverse=True)
    lo, hi = np.floor(dates.min()) - step, np.ceil(dates.max()) + step
    grid = np.arange(lo, hi + step, step)
    tables = [CubicSpline(grid, v) for v in force_tables(kernel, grid)]
    seed = np.zeros((2, 3 * N, NC))
    for body, start in [(SAT, 0), (EARTH, 6)]:
        seed[0, 3 * body : 3 * body + 3, start : start + 3] = np.eye(3)
        seed[1, 3 * body : 3 * body + 3, start + 3 : start + 6] = np.eye(3) / 365.25

    def rhs(t, state):
        x, v = state.reshape(seed.shape)
        acc = tables[0](t) @ x
        acc[:, -3:] += tables[1](t)
        return np.stack((v, acc)).ravel()

    pos = np.empty((len(dates), N, 3, NC))
    for side in (-1, 1):
        ids = np.where((dates - EPOCH) * side >= 0)[0][::side]
        if len(ids):
            sol = solve_ivp(
                rhs,
                (EPOCH, dates[ids[-1]]),
                seed.ravel(),
                method="DOP853",
                t_eval=dates[ids],
                rtol=2e-10,
                atol=2e-14,
                max_step=step * 2,
            )
            if not sol.success:
                raise RuntimeError(sol.message)
            pos[ids] = sol.y[: 3 * N * NC].T.reshape(-1, N, 3, NC)
    return pos[rev]


def observable_response(kernel, obs, step):
    groups = [obs[key] for key in ("tx", "bounce", "rx", "sky_tx", "sky_rx")]
    pos = orbit_response(kernel, np.concatenate(groups), step)
    tx, bounce, rx, sky2, sky3 = np.split(pos, np.cumsum(list(map(len, groups)))[:-1])
    # Positions are km. We fit one-way-equivalent metres and tangent-plane mas.
    project = lambda w, delta: np.einsum("ni,nij->nj", w, delta)
    rr = 1000 * (
        project(obs["wu"], bounce[:, SAT] - tx[:, EARTH])
        + project(obs["wd"], bounce[:, SAT] - rx[:, EARTH])
    )
    rr[:, COLS.index("lambda27")] += obs["optical"]
    sky = np.einsum(
        "nax,nxc->nac", obs["sky_grad"], 1000 * (sky2[:, SAT] - sky3[:, EARTH])
    )
    return rr, sky
