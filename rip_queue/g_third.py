"""Third-shell magnetic projections and shared calibration on any seeded target."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from types import SimpleNamespace
import numpy as np
from . import g_records as rec, third_debit as td, third_sweep
from .data import save, sha
from .g_return import jsonable

ROOT = rec.ROOT
WEIGHT = rec.c.WEIGHT
ro = td.n3.readout


def score(y, s):
    y = np.asarray(y)
    rows = td.readings()
    if not np.isfinite(y).all() or min(y) < 0 or not 0.75 <= s <= 1.25:
        raise ValueError("Invalid prediction")

    def at(v):
        z = [td.mixture.signed_error(a / v, b) for a, b in zip(y, rows, strict=True)]
        missed = [i for i, x in enumerate(z) if abs(x) > 2.0]
        return dict(signed=z, missed=missed, passes=len(rows) - len(missed))

    lo = np.array([2 * r["lower"] - r["observed"] for r in rows])
    hi = np.array([2 * r["upper"] - r["observed"] for r in rows])
    floor = y / hi
    ceiling = np.divide(y, lo, out=np.full_like(y, np.inf, dtype=float), where=lo > 0)
    common = td.measurements.shared_scale(y, rows, 2)
    return dict(
        prediction=y,
        original=at(1.0),
        adjusted=at(s),
        scale=s,
        common=common,
        least=float(max(floor)),
        most=float(min(ceiling)),
        binding=[int(floor.argmax()), int(ceiling.argmin())],
    )


def tag(d, a):
    l, i = d["targets"][str(a)]
    return f"{l+i+1}{'spd'[l]}"


class Third:
    """Linear angular amplitudes and diagonal total intensities on active exits."""

    def __init__(self, atom):
        d, blocks = atom.direct, atom.blocks
        waves = atom.d.packets
        rows = td.readings()
        self.j = list(waves)
        self.proj = [td.integrals.generate_projector(d, n) for n in (144, 224, 320)]
        self.check = td.measure(d, blocks, self.proj, rows)
        self.spread = max(
            abs(self.check["totals"][k] - v)
            for k, v in td.n3.projected_totals(d, self.proj[1], blocks).items()
        )
        index = {}
        offset = 0
        for j, w in waves.items():
            for i, (a, l) in enumerate(w["labels"][1:]):
                index[j, a, l] = offset + i
            offset += len(w["labels"]) - 1
        self.n = offset
        last = self.proj[-1]
        active = []
        ki = d["ki"]
        for j, t in blocks.items():
            for (a, l, b, first), (u, v, x, y) in zip(
                t, last["projected"][str(j)], strict=True
            ):
                if (a, l) != (u, v):
                    raise ArithmeticError("Mismatched projection")
                if j in waves and tag(d, a)[0] == "3":
                    idx = index[j, a, l]
                    active.append(
                        (idx, a, j, l, np.asarray(b) - 1j * first + complex(x, y))
                    )
        self.keep = np.array([z[0] for z in active])
        self.old = np.stack([z[-1] for z in active], axis=1)
        self.weight = np.zeros((len(active), 3))
        for i, (_, a, j, l, b) in enumerate(active):
            self.weight[i, d["targets"][str(a)][0]] = np.pi * (2 * j + 1) / ki**2
        self.const = (
            np.array(self.check["prediction"][-3:])
            - ((abs(self.old) ** 2).T @ WEIGHT) @ self.weight
        )
        assert [x["orbital"] for x in rows[-3:]] == ["3s", "3p", "3d"]
        base = []
        mat = []
        by_angle = []
        for i, row in enumerate(rows[:-3]):
            angle = np.radians(row["angle_deg"])
            co = np.cos(angle)
            (key,) = [k for k in d["targets"] if tag(d, k) == row["orbital"]]
            l = d["targets"][key][0]
            k = d["k"][key]
            qz = ki - k * co
            q = np.hypot(qz, k * np.sin(angle))
            moment = sum(
                w * ro.spherical_bessel(l, q * r)
                for w, r in zip(d["overlaps"][key], d["edge"], strict=True)
            )
            for m in range(l + 1):

                def angular(j, ell):
                    return (
                        np.sqrt(np.pi * (2 * j + 1))
                        / (1j * np.sqrt(ki * k))
                        * 1j ** (j - ell)
                        * ro.cg(l, m, ell, -m, j)
                        * ro.harmonic(ell, -m, co)
                    )

                z = (
                    -2
                    * 1j**l
                    * np.sqrt(4 * np.pi)
                    * ro.sign(m)
                    * ro.harmonic(l, m, qz / q)
                    * moment
                    / q**2
                )
                b = np.full(2, z, complex)
                for j, t in blocks.items():
                    for a, ell, x, first in t:
                        if a == int(key):
                            b += angular(j, ell) * (np.asarray(x) - 1j * first)
                base.append(b)
                mat.append(
                    [
                        angular(j, ell) if a == int(key) else 0.0
                        for _, a, j, ell, _ in active
                    ]
                )
                by_angle.append(np.eye(17)[i] * (k / ki) * (2 if m else 1))
        self.base = np.array(base).T
        self.mat = np.array(mat).T
        self.by_angle = np.array(by_angle)
        self.released = np.column_stack(
            [abs(self.mat) ** 2 @ self.by_angle, self.weight]
        )
        np.testing.assert_allclose(
            self(np.zeros((1, 2, self.n), complex))[0],
            self.check["prediction"],
            rtol=0.0,
            atol=2.0e-10,
        )

    def __call__(self, z):
        live = z[:, :, self.keep]
        power = np.abs(self.base + live @ self.mat) ** 2
        y = (WEIGHT @ power) @ self.by_angle
        q = self.const + (WEIGHT @ abs(self.old + live) ** 2) @ self.weight
        return np.column_stack([y, q])

    def event(self, z, release):
        x = np.concatenate([z[j][:, :, 1:] for j in self.j], axis=2)
        extra = np.concatenate([release[j][:, 1:] for j in self.j], axis=1)
        return self(x).mean(axis=0) + (WEIGHT @ extra[:, self.keep]) @ self.released


def parents():
    from . import causal_transfer as tx

    cat = rec.cs.fr.catalog()
    cases = rec.frozen()
    result = dict(
        code=sha(__file__),
        source=sha(td.FILE),
        rows=td.readings(),
        references={
            k: score([v[k] for v in td.readings()], 1.0) for k in ("pecs", "ccc")
        },
        tests={},
    )
    archive = tx.Archive()
    for n in (34, 36):
        st = rec.cs.st
        waves = rec.cs.fr.fa.pool.pb.packets(
            st.h.LIVE, st.h.EXTRA, n, 54.4, rec.cs.fr.fa.pool.WIDE
        )
        raw = third_sweep.packets()[str(n)]
        blocks = {
            int(j): [
                (a, l, [complex(*b) for b in pair], first) for a, l, pair, first in row
            ]
            for j, row in raw["blocks"].items()
        }
        atom = SimpleNamespace(
            blocks=blocks, direct=raw["direct"], d=SimpleNamespace(packets=waves)
        )
        reader = Third(atom)
        check = 0.0
        for i, idx in enumerate(archive.index):
            z, rel = rec.cs.fr.scatter(waves, cat[idx])
            check = max(
                check, max(abs(reader.event(z, rel) - archive.saved[str(n)][1][i, 0]))
            )
        if check > 1.0e-9:
            raise ArithmeticError(("Independent n3 detector", check))
        tests = {}
        for name, t in cases.items():
            width = float(name.split("/")[1])
            y = np.zeros(20)
            for i, p in t["mix"]:
                if width and i in rec.cs.p.events():
                    z, meta = rec.cs.p.cf.Event(waves, *cat[i]).pulse(width)
                    rel = {j: np.zeros_like(v[0].real) for j, v in z.items()}
                else:
                    z, rel = rec.cs.fr.scatter(waves, cat[i])
                y += p * reader.event(z, rel)
            if name != rec.COMMON:
                np.testing.assert_allclose(
                    y, t["scores"][str(n)]["third"]["prediction"], rtol=0.0, atol=1.0e-9
                )
            tests[name] = score(y, t["level"])
            assert tests[name]["adjusted"]["passes"] == 20
        result["tests"][str(n)] = dict(
            error=check, spread=reader.spread, background=reader.check, tests=tests
        )
        print(
            n,
            check,
            reader.spread,
            [(v["original"]["passes"], v["least"], v["most"]) for v in tests.values()],
            flush=True,
        )
    save(ROOT / "parents.json", jsonable(result))


if __name__ == "__main__":
    parents()
