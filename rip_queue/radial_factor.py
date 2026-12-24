"""Isolate lower radial changes with fresh collisions, no altered return weights."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from itertools import product
import json
import numpy as np
from . import radial_pair as pair, radial_cross as c
from .data import save, sha
from .g_return import jsonable

s, r, ROOT = pair.split, pair.r, pair.ROOT
CORNERS = tuple(map("".join, product("AH", repeat=3)))
KEYS = ["raw 2p", "2s", "2p", "3s", "extra 3s", "short extra 3s", "long extra 3s"]


def effects(y):
    return {
        tag: {k: y[k[:i] + "H" + k[i + 1 :]] - y[k] for k in CORNERS if k[i] == "A"}
        for i, tag in enumerate("spd")
    }


def panel(k):
    if k not in CORNERS:
        raise ValueError(k)
    anchor = len(set(k)) == 1
    if anchor:
        file = r.path(k[0], 7, 54.4, 5)
        wave = r.wave(k[0], 7, 54.4, 5)
    else:
        (file,) = ROOT.glob(f"brain*-cross/{k}.npz")
        if (
            sha(file) + "  ./" + file.name
            not in file.with_name("files.sha256").read_text().splitlines()
        ):
            raise ValueError("Remote receipt")
        wave = c.read(file, k)
    cfg = c.config(k)
    d = json.loads(json.dumps(r.rec.born.calculate(34, ROOT, config=cfg)))
    info = r.rec.gen.low_target(max(cfg.inner, cfg.bound_radius))
    np.testing.assert_allclose(
        wave["orbitals"], info["spectrum"], rtol=0.0, atol=2.0e-10
    )
    actual = list(map(tuple, wave["labels"]))
    chans = r.w.a.scattering.channel_list(r.rec.gen.TARGET, 5)
    limit = r.rec.gen.TARGET[0].energy + 54.4 / r.w.a.readout.HARTREE_EV
    np.testing.assert_array_equal(
        actual, [(idx, l) for idx, l in chans if r.rec.gen.TARGET[idx].energy < limit]
    )
    proj = [
        r.p.third.td.integrals.generate_projector(d, i)["projected"]["5"]
        for i in (224, 320)
    ]
    b = wave["start"]
    ids, m = zip(*r.freeze()["mix"])
    m = np.array(m) / sum(m)
    z = []
    error = 0.0
    flux = max(wave["defects"])
    for i in ids:
        result, release = r.p.cs.fr.scatter({5: wave}, r.catalog()[i])
        z.append(result[5][0])
        flux = max(
            flux, np.max(abs((abs(b + z[-1]) ** 2 + release[5]).sum(axis=1) - 1))
        )
    z = np.stack(z)
    fac = s.SPIN * np.pi * 11 / d["ki"] ** 2
    raw = 0.0
    totals = np.zeros((3, 3, 2))
    parts = {}
    for (a, l, first), (t, h, u, v), (t1, h1, u1, v1) in zip(
        d["born"]["5"], *proj, strict=True
    ):
        if (t, h) != (a, l) or (t1, h1) != (a, l):
            raise ValueError("Wrong wave")
        name = r.p.third.tag(d, a)
        if name not in ("2s", "2p", "3s"):
            continue
        ix = actual.index((a, l))
        error = max(
            error,
            abs(complex(u, v) - complex(u1, v1)),
            abs(wave["born"][ix] - 1j * first),
        )
        bg = b[:, ix] - 1j * first + complex(u1, v1)
        if name == "2p":
            raw += fac @ abs(b[:, ix]) ** 2
        totals[("2s", "2p", "3s").index(name)] += s.expand(bg, z[:, :, ix], m) * fac
        if name == "3s":
            for i in pair.PAIR:
                ref = pair.solve(wave, i)
                h = ids.index(i)
                error = max(error, np.max(abs(ref["column"] - b - z[h])))
                parts[i] = m[h] * (abs(bg + z[h, :, ix]) ** 2 - abs(bg) ** 2) * fac
    values = np.array(
        [
            raw,
            *totals.sum(axis=(1, 2)),
            totals[2, 1:].sum(),
            *(parts[i].sum() for i in pair.PAIR),
        ]
    )
    if anchor:
        sub = r.rec.read(ROOT / f"subset-{k[0]}7-c.json")
        data = r.rec.read(ROOT / f"pair-{k[0]}7.json")["paths"]
        error = max(
            error,
            abs(raw - sum(sub["raw"][0][1])),
            np.max(abs(totals - sub["integral"][0])),
        )
        for i in pair.PAIR:
            path = data[str(i)]
            ref = np.array(path["waves"][4]["three_s"])
            error = max(error, max(abs(parts[i] - path["mass"] * (ref[2] - ref[0]))))
    if error > 1.0e-9 or flux > 1.0e-7:
        raise ArithmeticError((error, flux))
    return dict(
        counts=cfg.counts,
        open=len(actual),
        values=values,
        integral=totals,
        parts=parts,
        sha=sha(file),
        defect=flux,
        error=error,
    )


if __name__ == "__main__":
    r.verify("cross")
    tests = {}
    for k in CORNERS:
        y = tests[k] = panel(k)
        print(k, y["values"], flush=True)
    diff = effects({k: v["values"] for k, v in tests.items()})
    save(
        ROOT / "factor.json",
        jsonable(
            dict(
                code=sha(__file__),
                freeze=sha(ROOT / "cross.sha256"),
                keys=KEYS,
                tests=tests,
                increases=diff,
            )
        ),
    )
