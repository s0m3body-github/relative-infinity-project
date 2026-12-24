"""Two independent propagators on one open, trapped, finite-difference chain."""
import math
import numpy as np
from scipy.fft import dst
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.special import expit
from .... import pump

try:
    from numba import njit
except ImportError:
    njit = None

NUMBERS = (10, 20)


def mesh(n, radius, ratio, depths):
    """x in long cells, ratio = hbar times angular trap frequency / recoil energy."""
    x = np.arange(1-radius*n, radius*n)/n
    return (x, (np.pi*ratio*x/2)**2, -depths[0]*np.cos(2*np.pi*x)**2,
            -depths[1]*np.cos(np.pi*x)**2)


def initial(V, n, keep, temperature=1.2):
    """Fermi occupation on the full finite box. Evolve only the requested low modes."""
    J = (n/np.pi)**2
    d, b = 2*J+V, np.full(len(V)-1, -J)
    E = eigh_tridiagonal(d, b, eigvals_only=True)
    Ek, U = eigh_tridiagonal(d, b, select="i", select_range=(0, keep-1), lapack_driver="stebz")
    np.testing.assert_allclose(Ek, E[:keep], atol=1e-8, rtol=0.)
    occ = []
    for N in NUMBERS:
        mu = brentq(lambda z: expit((z-E)/temperature).sum()-N, E[0]-100, E[-1]+100)
        occ.append(expit((mu-E)/temperature))
    return E, U, np.array(occ)


def wave(x, static, depth, E, U, n, ms, per_ms, direction=1, *, cycles=2):
    """Symmetric split step. Exact Dirichlet kinetic evolution by sine transform."""
    steps = math.ceil(ms*per_ms)
    dt = ms*pump.RATE/steps
    j = np.arange(1, len(x)+1)
    kinetic = 4*(n/np.pi)**2*np.sin(np.pi*j/(2*(len(x)+1)))**2
    phase = np.exp(-1j*dt*kinetic)
    psi = np.ascontiguousarray(U.T, dtype=complex)
    rows = [U**2]
    error = 0.
    for _ in range(cycles):
        for i in range(steps):
            z = direction*((i+.5)/steps)
            half = np.exp(-.5j*dt*(static-depth*np.cos(np.pi*(x-z))**2))
            psi *= half
            psi = dst(psi, type=1, norm="ortho", overwrite_x=True)
            psi *= phase
            psi = dst(psi, type=1, norm="ortho", overwrite_x=True)
            psi *= half
        rows.append(abs(psi.T)**2)
        error = max(error, float(abs(rows[-1].sum(0)-1).max()))
    return np.array(rows), np.array(rows), error


def _advance(a, b, diagonal, co, si, link, steps, direction):
    # Rows 0 and -1 are the walls. Update the older of two simultaneous real
    # quadratures in place. The number of steps is a multiple of four.
    for step in range(steps):
        phi = 2*math.pi*direction*(step+.5)/steps
        c, s = math.cos(phi), math.sin(phi)
        for j in range(len(diagonal)):
            v = diagonal[j]+co[j]*c+si[j]*s
            for k in range(a.shape[1]):
                a[j+1, k] = v*b[j+1, k]+link*(b[j, k]+b[j+2, k])-a[j+1, k]
        a, b = b, a


def _numpy_advance(a, b, diagonal, co, si, link, steps, direction):
    for step in range(steps):
        phi = 2*math.pi*direction*(step+.5)/steps
        v = diagonal+co*math.cos(phi)+si*math.sin(phi)
        a[1:-1] = v[:, None]*b[1:-1]+link*(b[:-2]+b[2:])-a[1:-1]
        a, b = b, a


advance = njit(_advance) if njit is not None else _numpy_advance


def local(x, static, depth, E, U, n, ms, limit, offset, direction=1, *, cycles=2):
    """Four-step return. Separate action conservation and positive camera intensity."""
    J = (n/np.pi)**2
    bound = max(4*J+max(static)+10., depth-min(static))
    if not 0 < limit < 1 or not 0 <= offset <= 10:
        raise ValueError("outside frozen bound")
    steps = 4*math.ceil(ms*pump.RATE*bound/(4*limit))
    dt = ms*pump.RATE/steps
    c = -dt*(E+offset)
    s = np.sqrt(1-c*c)
    a = np.zeros((len(x)+2, 2*len(E)))
    b = np.zeros_like(a)
    b[1:-1, :len(E)] = U/np.sqrt(s)
    a[1:-1, :len(E)] = c*U/np.sqrt(s)
    a[1:-1, len(E):] = U*np.sqrt(s)
    diagonal = -2*dt*(2*J+static+offset-depth/2)
    co = dt*depth*np.cos(2*np.pi*x)
    si = dt*depth*np.sin(2*np.pi*x)
    image, signed = [], []
    error = 0.
    for i in range(cycles+1):
        if i:
            advance(a, b, diagonal, co, si, 2*dt*J, steps, direction)
        ar, ai = np.split(a[1:-1], 2, axis=1)
        br, bi = np.split(b[1:-1], 2, axis=1)
        image.append(.5*(ar*ar+ai*ai+br*br+bi*bi))
        signed.append(br*ai-bi*ar)
        error = max(error, float(abs(signed[-1].sum(0)-1).max()))
    return np.array(image), np.array(signed), error
