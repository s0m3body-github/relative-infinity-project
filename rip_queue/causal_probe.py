"""Partial-wave timing checks at the carrier pole with independent sector inputs."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import causal_panel as p, two_pole as pole
from .data import save, sha
from .g_return import jsonable

cp, cf, st, ROOT = p.cp, p.cf, p.st, p.ROOT
HBAR = 0.6582119569
CROSS = float(pole.energy())
MODES = {42911: 8, 68177: 6, 55297: 12, 26244: 12}


def measure(w, j, event, e, eps=0.0):
    kind, args = event
    # Change just the storage paths. Excited paths and all external response stay fixed.
    obj = cf.Event({j: w}, kind, args)
    q = obj.ports[j, 0]
    L, _, _, _, delay = cf.geometry(dict(w, energy=e), kind, args)
    p0 = cf.ts.momenta(w)[0]
    p1 = cf.ts.momenta(dict(w, energy=e))[0]
    phase = 2 * L * (p1 * (1 + eps) - p0)
    z = np.exp(1j * phase)
    unit = delay * HBAR * (1 + eps)

    def steady(x):
        a = z * np.exp(1j * x)
        state = np.linalg.solve(np.eye(obj.m) - q.A * a, q.f)
        return q.prompt + q.C @ (a * state), state

    y, x = steady(0.0)
    dwell = float(np.vdot(x, x).real)
    h = 2.0e-6

    def derivative(h):
        return np.vdot(y, steady(h)[0] - steady(-h)[0]).imag / (2 * h)

    deriv = (4 * derivative(h / 2) - derivative(h)) / 3
    if abs(deriv - dwell) > 2.0e-5 * max(1.0, dwell):
        raise ArithmeticError("Delay derivative mismatch")
    take = w["labels"][:, 0] == w["visible"][2]
    amp = np.column_stack([q.prompt, q.C * z])
    r = dict(
        roundtrip_fs=unit,
        delay_fs=dwell * unit,
        derivative_fs=deriv * unit,
        stationary_p=float(np.linalg.norm(y[take]) ** 2),
        pulse={},
    )
    for width in cp.WIDTHS:
        g, info = cp.record(q.A * z, q.f, cp.LOBE * HBAR / (width * unit))
        powers = np.einsum("ni,ij,nj->n", amp, g, amp.conj()).real
        if abs(powers.sum() - np.linalg.norm(q.b) ** 2) > 1.0e-9:
            raise ArithmeticError("Unbalanced sector")
        r["pulse"][str(width)] = dict(
            stored=info["stored"], p=powers[take].sum(), remainder=info["remaining"]
        )
    return r


def study():
    cat = p.events()
    out = dict(
        energy=CROSS,
        code=sha(__file__),
        panel=sha(p.DIR / "manifest.json"),
        tests={},
        sectors={},
    )
    for n in (34, 36):
        waves = p.fr.fa.pool.pb.packets(st.h.LIVE, st.h.EXTRA, n, 54.4, range(1, 17))
        for i, j in MODES.items():
            f = ROOT / "sectors" / f"n{n}-{CROSS:g}-j{j}.npz"
            with np.load(f) as a:
                w = dict(a)
            if (w["energy"], w["j"], w["n"]) != (CROSS, j, n):
                raise ValueError("Wrong wave")
            np.testing.assert_array_equal(w["labels"], waves[j]["labels"])
            status = {
                k: float(w[k]) for k in ("base_defect", "loaded_defect", "symmetry")
            }
            if max(status.values()) > 1.0e-7:
                raise ArithmeticError("Bad sector")
            out["sectors"][f.name] = dict(sha=sha(f), **status)
            t = out["tests"][f"{n}-{i}"] = dict(j=j, event=cat[i])
            t["center"] = measure(waves[j], j, cat[i], 54.4)
            t["frozen"] = measure(waves[j], j, cat[i], CROSS)
            t["local"] = measure(w, j, cat[i], CROSS)
            t["offset"] = {
                str(de): measure(w, j, cat[i], CROSS + de)
                for h in (0.0001, 0.001, 0.005, 0.01, 0.025)
                for de in (-h, h)
            }
            t["radius"] = {
                str(dr): measure(w, j, cat[i], CROSS, dr)
                for h in (1.0e-6, 1.0e-5, 1.0e-4)
                for dr in (-h, h)
            }
            print(
                n,
                i,
                j,
                *[
                    (
                        a,
                        round(t[a]["delay_fs"], 5),
                        round(t[a]["pulse"]["0.02"]["stored"], 6),
                    )
                    for a in ["center", "frozen", "local"]
                ],
                flush=True,
            )
    save(ROOT / "probe.json", jsonable(out))


if __name__ == "__main__":
    study()
