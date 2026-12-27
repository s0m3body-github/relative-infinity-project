"""Momentum selection under an ideal band test after a controlled release."""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
from scipy.special import j0

HISTORY = (0, 1, 2, 4, 8, 16, 32, 128, 1024, 10000, 100000)


def spectrum(K, u, m):
    c = 4*np.cos(K[:, None]/2)
    root = np.hypot(u, c)
    rho = -np.sign(u)*c/(root+abs(u))
    x = np.cos(2*np.pi*np.arange(m)/m)
    # Momentum amplitude of the exponentially localized bound orbital.
    f = np.sqrt(abs(u)/root)*(1-rho*rho)/(1+rho*rho-2*rho*x)
    return c, x, f


def factors(n, m, u, tau):
    k = 2*np.pi*np.fft.fftfreq(n)
    out = np.empty((n, 2), complex)
    for start in range(0, n, 128):
        r = slice(start, start+128)
        c, x, f = spectrum(k[r], u, m)
        weights = f**2
        weights /= weights.sum(axis=1, keepdims=True)
        for i, h in enumerate((c, 4*np.sin(k[r, None]/2))):
            out[r, i] = (weights*np.exp(1j*tau*h*x)).sum(axis=1)
    return out.T


def history(z, alt, passed):
    prob = abs(z)**2
    w = prob**passed
    posterior = w/w.sum()
    a = z**passed
    a = a/np.linalg.norm(a)
    again = float(posterior@prob)
    return {"through": float(w.mean()), "next": again, "switch": float(posterior@(abs(alt)**2)),
            "increase": float((posterior@((prob-again)**2))/again),
            "fresh": float(np.linalg.norm(np.sqrt(posterior)*z)**2),
            "dephased": float((abs(a)**2)@prob), "coherent": float(np.linalg.norm(a*z)**2),
            "switched_coherent": float(np.linalg.norm(a*alt)**2),
            "reverse_selected": float(np.linalg.norm(a*z.conj())**2)}


def coordinate(u, tau, size):
    # Independent open relative chain with the interaction in the central site.
    n = 2*size+1
    diag = np.zeros(n)
    diag[size] = u
    idx = 0 if u < 0 else n-1
    amps = factors(16, 256, u, tau)
    err = back = stayed = 0.
    for i in (0, 2, 5, 7, 8, 11):
        k = 2*np.pi*np.fft.fftfreq(16)[i]
        hop = -2*np.cos(k/2)*np.ones(n-1)
        if i == 8:
            f = diag/u
        else:
            f = eigh_tridiagonal(diag, hop, select="i", select_range=(idx, idx))[1][:, 0]
        h = diags([hop, diag, hop], [-1, 0, 1], format="csr")
        stayed = max(stayed, abs(1-abs(f@expm_multiply(-1j*tau*h, f))**2))
        for j, phase in enumerate((0., np.pi/2)):
            d = -2*np.cos(k/2-phase)*np.ones(n-1)
            g = -1j*tau*diags([d, d], [-1, 1], format="csr")
            a = expm_multiply(g, f)
            err = max(err, abs(f@a-amps[j, i]))
            back = max(back, np.linalg.norm(expm_multiply(-g, a)-f))
    return dict(error=err, reverse=back, undriven=stayed)


def unselected(u, tau, n=2048, m=512):
    k = 2*np.pi*np.fft.fftfreq(n)
    out = {}
    c, x, f = spectrum(k, u, m)
    for count in (1, 2, 4, 8, 16):
        g = np.exp(1j*c*x*tau*count)
        amp = (f*f*g).mean(axis=1)
        work = u*(abs((f*g).mean(axis=1))**2-abs(f.mean(axis=1))**2)
        out[str(count)] = dict(survival=float((abs(amp)**2).mean()), mean_work=float(work.mean()))
    return out


def tail(m, tau):
    # One maximum per 2 pi. The two endpoints together make one full Gaussian.
    return 1/(2*tau*np.sqrt(2*np.pi*m))


def series(u, tau):
    z, b = factors(16384, 256, u, tau)
    a, d = factors(4096, 512, u, tau)
    small = factors(256, 128, u, tau)
    check = coordinate(u, tau, 128)
    check["internal"] = max(np.max(abs(z[::4]-a)), np.max(abs(b[::4]-d)))
    check["range"] = max(0., np.max(abs(z))-1, np.max(abs(b))-1)
    rows = {}
    for m in HISTORY:
        y = history(z, b, m)
        ref = history(a, d, m)
        y["grid"] = max(abs(ref[k]-y[k]) for k in ("next", "switch", "through"))
        y["coarse_through"] = history(*small, m)["through"]
        y["tail_ratio"] = y["through"]/tail(m, tau) if m else None
        y["scaled_failure"] = 2*m*(1-y["next"]) if m else None
        y["switch_limit_error"] = y["switch"]-j0(4*tau)**2
        check["match"] = max(check.get("match", 0.),
                             *(abs(y["next"]-y[k]) for k in ("fresh", "coherent", "dephased", "reverse_selected")),
                             abs(y["switch"]-y["switched_coherent"]),
                             abs(history(z, b, m+1)["next"]-y["next"]-y["increase"]))
        rows[str(m)] = y
    free = unselected(u, tau)
    check["unselected"] = abs(free["1"]["survival"]-rows["0"]["next"])
    return dict(u=u, tau=tau, selected=rows, uninterrupted=free, limiting_switch=j0(4*tau)**2,
                fixed={str(i): [abs(z[i])**2, abs(b[i])**2] for i in (0, 4096, 8192)},
                checks=check, flags=[k for k, v in check.items() if v > 1e-10])
