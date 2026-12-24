"""A symmetric decomposition of the measured-count changes at fixed path weights."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import radial_pair as p
from .data import save, sha
from .g_return import jsonable

s, r, ROOT = p.split, p.r, p.ROOT
TAGS = ["1s", "other bound", "s+", "p+", "d+", "f+", "g+"]
LABELS = ["diagonal and background", "numerator", *TAGS]
JS = range(1, 17)


def increment(num, beta):
    """Split Δ(N/B) into numerator and additive denominator contributions."""
    a, b = beta.sum(axis=1)
    if np.any(a.real <= 0) or np.any(b.real <= 0):
        raise ValueError("Nonpositive real part")
    return np.concatenate(
        [
            ((num[1] - num[0]) * (1 / a + 1 / b) / 2)[None],
            -(num[0] + num[1]) * (beta[1] - beta[0]) / (2 * a * b),
        ]
    )


def one(k, n, i):
    doc, data = r.load(k, n)
    layer = s.layers(doc, data)
    w = layer["weight"] ** 0.5
    idx = data["ids"].tolist().index(i)
    total = layer["amp"][idx] * w
    bare = (layer["base"] + layer["direct"].sum(axis=0)) * w
    d, proj = s.projector(k, 54.4)
    num = np.zeros((16, 4, 2), complex)
    beta = np.zeros((16, len(TAGS), 2), complex)
    diag = np.zeros_like(num)
    base = np.zeros_like(num)
    full = np.zeros_like(num)
    details = []
    for j in JS:
        a = j - 1
        wave = r.wave(k, n, 54.4, j)
        z = p.solve(wave, i)
        labels = list(map(tuple, wave["labels"]))
        ids = wave["labels"][:, 0]
        v = wave["orbitals"][ids]
        groups = np.where(ids == 0, 0, np.where(v[:, 2] < 0, 1, 2 + v[:, 0])).astype(
            int
        )
        for h in range(len(TAGS)):
            beta[a, h] = z["admittance"][:, groups == h].sum(axis=1)
        np.testing.assert_allclose(
            beta[a].sum(axis=0), z["beta"], atol=1.0e-12, rtol=1.0e-13
        )
        for target in np.unique(ids[v[:, 2] > 0]):
            mask = ids == target
            l, order, energy = wave["orbitals"][target]
            ix = np.flatnonzero(mask)[0]
            term = z["admittance"][:, mask].sum(axis=1)
            details.append(
                dict(
                    j=j,
                    l=int(l),
                    order=int(order),
                    energy=energy,
                    phase=z["phase"][ix],
                    axis2=(z["axis"][:, mask] ** 2).sum(axis=1),
                    part=p.complex_list(term),
                )
            )
        if np.min(abs(z["eta"])) < 1.0e-12:
            raise ArithmeticError("Zero numerator")
        for (target, l, first), (t2, l2, re, im) in zip(
            d["born"][str(j)], proj[-1]["projected"][str(j)], strict=True
        ):
            state = r.p.third.tag(d, target)
            if (target, l) != (t2, l2):
                raise ValueError("Projection mismatch")
            if state not in ("2s", "2p", "3s"):
                continue
            ix = labels.index((target, l))
            # The diagonal includes the background partial wave. The infinite
            # Born correction is added below to the angular remainder.
            if state == "3s":
                sl = slice(3, 4)
                factor = np.sqrt(s.SPIN * np.pi * (2 * j + 1) / d["ki"] ** 2)[None]
                correct = complex(re, im) - 1j * first
            else:
                h = int(state == "2p")
                col = r.p.cs.fr.fa.amplitudes(
                    d["ki"], d["k"][str(target)], j, l, h, [40]
                )[0, :, None]
                sl = slice(h, h + len(col))
                factor = col * w[sl]
                correct = 0.0
            for dest, source in [
                (base, wave["start"]),
                (full, z["column"]),
                (diag, z["diagonal"]),
            ]:
                dest[a, sl] += factor * (source[:, ix] + correct)
            num[a, sl] += factor * z["moved"][:, ix] * z["beta"]
    rest = bare - base[:, :3].sum(axis=0)
    err = np.max(abs(rest + full[:, :3].sum(axis=0) - total))
    if err > 1.0e-10:
        raise ArithmeticError(("Measured column", err))
    return dict(
        total=total,
        bare=bare,
        full=full,
        diag=diag,
        base=base,
        num=num,
        beta=beta,
        rest=rest,
        error=err,
        levels=details,
    )


def compare(n, i):
    a, b = [one(k, n, i) for k in "AH"]
    # Partial waves interfere at a fixed angle, whereas the 3s integral
    # sums separate partial intensities. Both spin factors are in the fields.
    delta = increment(
        np.stack([a["num"], b["num"]]),
        np.stack([a["beta"], b["beta"]]).transpose(0, 2, 1, 3)[:, :, :, None],
    )
    all_terms = np.concatenate([(b["diag"] - a["diag"])[None], delta])
    err = max(
        a["error"],
        b["error"],
        np.max(abs(all_terms.sum(axis=0) - b["full"] + a["full"])),
    )
    if err > 1.0e-10:
        raise ArithmeticError(("Complex split", err))
    amp = a["full"] + b["full"]
    amp[:, :3] = a["total"] + b["total"]
    out = (amp.conj() * all_terms).real
    out[0] -= ((a["base"] + b["base"]).conj() * (b["base"] - a["base"])).real
    out[0, :, :3] = (amp[:, :3].conj() * (b["diag"] - a["diag"])[:, :3]).real - (
        (a["bare"] + b["bare"]).conj() * (b["base"] - a["base"])[:, :3]
    ).real
    # Reserve J=0 as a bookkeeping row for the full exterior remainder.
    rest = np.zeros((len(LABELS), 1, 4, 2))
    rest[0, 0, :3] = (
        (b["rest"] - a["rest"])
        * (a["total"] + b["total"] - a["bare"] - b["bare"]).conj()
    ).real
    out = np.concatenate([rest, out], axis=1)
    mass = dict(r.freeze()["mix"])[i]
    terms = mass * np.stack(
        (out[:, :, 0], out[:, :, 1:3].sum(axis=2), out[:, :, 3]), axis=-1
    )
    truth = []
    for k, item in zip("AH", [a, b]):
        rec = r.rec.read(ROOT / f"pair-{k}{n}.json")["paths"][str(i)]
        angular = mass * s.pair(abs(item["total"]) ** 2 - abs(item["bare"]) ** 2)
        np.testing.assert_allclose(
            s.excess(angular), rec["excess"], rtol=0.0, atol=1.0e-11
        )
        truth.append(np.r_[angular, rec["extra"]])
    change = truth[1] - truth[0]
    np.testing.assert_allclose(
        terms.sum(axis=(0, 1, 2)), change, rtol=0.0, atol=1.0e-11
    )
    return dict(
        mass=mass,
        error=err,
        truth=truth,
        change=change,
        terms=terms,
        beta=p.complex_list(np.stack((a["beta"], b["beta"]))),
        levels=[a["levels"], b["levels"]],
    )


if __name__ == "__main__":
    r.verify("resolve")
    lines = {}
    for n in (0, 4, 7):
        for i in p.PAIR:
            y = lines[f"{n}-{i}"] = compare(n, i)
            print(n, i, y["change"], y["terms"].sum(axis=(1, 2))[:, 2], flush=True)
    save(
        ROOT / "resolve.json",
        jsonable(
            dict(
                code=sha(__file__),
                freeze=sha(ROOT / "resolve.sha256"),
                labels=LABELS,
                targets=["A", "H"],
                axes=[
                    "source",
                    "J=1 to 16, row zero for the exterior",
                    "spin",
                    "S40, P40, 3s",
                ],
                tests=lines,
            )
        ),
    )
