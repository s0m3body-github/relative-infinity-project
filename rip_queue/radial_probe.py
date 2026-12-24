"""Compare the next radial and angular directions on exactly the same J=6 wave."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import radial_next as h, radial_split as s
from .data import save, sha
from .g_return import jsonable

r, ROOT = s.r, s.ROOT


def six(base, w):
    if (int(w["j"]), float(w["energy"])) != (6, 54.4):
        raise ValueError("Wrong wave")
    block = s.layers(*base)
    d, proj = s.projector(base[0]["target"], 54.4)
    coeff = np.pi * 13 / d["ki"] ** 2 * s.SPIN
    visible = w["visible"]
    labels = list(map(tuple, w["labels"]))
    b = w["start"]
    delta = []
    err = 0.0
    for i, prob in r.freeze()["mix"]:
        z, rel = r.p.cs.fr.scatter({6: w}, r.catalog()[i])
        err = max(err, np.max(abs((abs(b + z[6][0]) ** 2 + rel[6]).sum(axis=1) - 1)))
        delta.append(z[6][0])
    delta = np.array(delta)
    fresh = np.zeros_like(block["amp"])
    sums = np.zeros((3, 2))
    raw = 0.0
    for (a, l, first), (_, _, v1, v2) in zip(
        d["born"]["6"], proj[-1]["projected"]["6"], strict=True
    ):
        name = r.p.third.tag(d, a)
        if name not in ("2s", "2p", "3s"):
            continue
        slot = ["2s", "2p", "3s"].index(name)
        ix = labels.index((a, l))
        cur = b[:, ix] + delta[:, :, ix]
        if abs(w["born"][ix] - 1j * first) > 1e-9:
            raise ValueError("Born mismatch")
        if slot == 1:
            raw += coeff @ abs(b[:, ix]) ** 2
        sums[slot] += coeff * (
            block["mass"] @ abs(cur - 1j * first + complex(v1, v2)) ** 2
        )
        if slot < 2:
            col = r.p.cs.fr.fa.amplitudes(d["ki"], d["k"][str(a)], 6, l, slot, [40])[
                0, :, None
            ]
            fresh[:, slot : slot + len(col)] += cur[:, None, :] * col
    amp = block["amp"] - block["direct"][6] - block["ret"][:, 6] + fresh
    y = block["mass"] @ s.pair(block["weight"] * abs(amp) ** 2)
    if err > 1.0e-7:
        raise ArithmeticError(err)
    gidx = w["orbitals"][w["labels"][:, 0]]
    return dict(
        counts=w["counts"],
        open=len(gidx),
        positive=int(sum(gidx[:, 2] > 0)),
        defect=err,
        raw=raw,
        totals=sums,
        readout=y,
        ratio=y[0] / y[1],
        margin=s.excess(y),
    )


def study():
    r.verify("next")
    out = dict(code=sha(__file__), source=sha(ROOT / "next.sha256"), tests={})
    for k in "AH":
        base = r.load(k, 7)
        y = out["tests"][k] = {}
        for mode in ("6", "7", "g", "h"):
            if mode.isdigit():
                file = r.path(k, int(mode), 54.4, 6)
                wave = r.wave(k, int(mode), 54.4, 6)
            else:
                file = ROOT / "brain-next" / f"{k}-{mode}.npz"
                wave = h.read(file, k, mode)
                if (
                    sha(file) + "  ./" + file.name
                    not in file.with_name("files.sha256").read_text().splitlines()
                ):
                    raise ValueError("Remote receipt")
            y[mode] = dict(six(base, wave), sha=sha(file))
            print(k, mode, y[mode]["raw"], y[mode]["ratio"], y[mode]["totals"][2].sum())
        if abs(y["7"]["ratio"] - base[0]["tests"][r.NAME]["prediction"][61]) > 1.0e-10:
            raise ArithmeticError("Anchor")
    save(ROOT / "probe.json", jsonable(out))


if __name__ == "__main__":
    study()
