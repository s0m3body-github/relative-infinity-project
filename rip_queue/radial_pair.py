"""Dense and scalar reconstructions of the short and long path contributions."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import sys
import numpy as np
from . import radial_split as split, transit_predict as p
from .data import save, sha
from .g_return import jsonable

r, ROOT = split.r, split.ROOT
PAIR = (12, 13)


def branch(i):
    if i not in PAIR:
        raise ValueError(i)
    kind, args = r.catalog()[i]
    shape, law, rate, mode, delta = args
    if (kind, shape, law, mode, delta) != (
        "old",
        162,
        126,
        "cell",
        (-0.125 if i == 12 else 0.125),
    ):
        raise ValueError("Wrong path or strength")
    if tuple(p.gp.rp.LAWS[law]) != (1, 0, 1, 0, 2, 0):
        raise ValueError("Changed exchange")
    return args


def solve(w, i):
    index, law, rate, mode, offset = branch(i)
    shape = p.gp.rp.SHAPES[index]
    length = shape.radius * np.pi * (1 + offset)
    j = int(w["j"])
    labels = w["labels"]
    ids, l = labels.T
    levels = w["orbitals"]
    eps = levels[ids, 2]
    en = float(w["energy"]) / p.ds.es.HARTREE + levels[0, 2] - eps
    mom = np.sqrt(2 * en + (en / p.ds.es.C) ** 2)
    width = p.cells(levels)[ids]
    phase = mom * length
    leg = np.sinc(
        width * length * (1 + en / p.ds.es.C**2) / (2 * np.pi * mom)
    ) * np.exp(1j * phase)
    source = w["outgoing"] @ p.ds.es.port(shape, j)
    mask = (-1.0) ** ((levels[ids, 0] + l - j) / 2)
    pow = (abs(source) ** 2).sum(axis=1, keepdims=True)
    b = w["start"]
    if min(pow[:, 0]) <= 1.0e-20:
        raise ArithmeticError("Inactive source")
    axis = mask * abs(source) / np.sqrt(pow)
    load = rate * pow / 8
    reflect = 1 / (1 + load)
    trans2 = load * (2 + load) * reflect**2
    den = 1 - reflect * leg**2
    diagonal = b * (reflect - leg**2) / den
    w0 = leg * axis / den
    admittance = axis**2 * (1 + reflect * leg**2) / den
    beta = admittance.sum(axis=1)
    if min(beta.real) <= 0:
        raise ArithmeticError("Passivity")
    launch = w0 * b
    eta = launch.sum(axis=1)
    rerouted = 2 * trans2 * w0 * (eta / beta)[:, None]
    col = diagonal + rerouted
    z, inc, defect = p.scatter({j: w}, *branch(i))
    error = np.max(abs(col - (b + z[j][0])))
    if error > 1.0e-9:
        raise ArithmeticError(("Rank-one column", i, j, error))
    independent = abs((abs(col) ** 2 + inc[j]).sum(axis=1) - 1).max()
    if independent > 1.0e-9:
        raise ArithmeticError("Flux")
    return dict(
        column=col,
        diagonal=diagonal,
        moved=rerouted,
        eta=eta,
        beta=beta,
        admittance=admittance,
        launch=launch,
        axis=axis,
        phase=phase,
        load=load[:, 0],
        length=length,
        error=error,
        defect=max(defect, independent),
    )


def complex_list(x):
    return np.stack((x.real, x.imag), axis=-1)


def detail(k, n, tag):
    nominal = tag == "c" and n in (0, 4, 7)
    weights = dict(r.freeze()["mix"])
    e = r.w.ENERGY[tag]
    d, proj = split.projector(k, e)
    src = {j: r.wave(k, n, e, j) for j in (range(1, 17) if nominal else split.JS)}
    out = {}
    for i in PAIR:
        table = []
        error = defect = 0.0
        for j, w in src.items():
            z = solve(w, i)
            error = max(error, z["error"])
            defect = max(defect, z["defect"])
            a3 = next(a for a in d["targets"] if d["targets"][a] == [0, 2])
            idx = list(map(tuple, w["labels"])).index((int(a3), j))
            pos = next(
                i for i, row in enumerate(d["born"][str(j)]) if row[0] == int(a3)
            )
            first = d["born"][str(j)][pos][2]
            correct = complex(*proj[-1]["projected"][str(j)][pos][2:]) - 1j * first
            direct = w["start"][:, idx]
            diag = z["diagonal"][:, idx]
            changed = z["column"][:, idx]
            weight = split.SPIN * np.pi * (2 * j + 1) / d["ki"] ** 2
            levels = w["orbitals"][w["labels"][:, 0]]
            pos = levels[:, 2] > 0
            ground = w["labels"][:, 0] == 0
            masks = [
                ground,
                np.arange(len(levels)) == idx,
                (levels[:, 2] < 0) & ~ground & (np.arange(len(levels)) != idx),
                pos,
            ]
            parts = weight * abs(np.stack([direct, diag, changed]) + correct) ** 2
            table.append(
                dict(
                    j=j,
                    three_s=parts,
                    unprojected=weight * abs(np.stack([direct, diag, changed])) ** 2,
                    power=abs(z["moved"][:, idx]) ** 2 * weight,
                    load=z["load"],
                    phase=z["phase"][[0, idx]],
                    beta=complex_list(z["beta"]),
                    eta=complex_list(z["eta"]),
                    admittance=complex_list(
                        np.stack(
                            [z["admittance"][:, mask].sum(axis=1) for mask in masks]
                        )
                    ),
                    launch=complex_list(
                        np.stack([z["launch"][:, mask].sum(axis=1) for mask in masks])
                    ),
                )
            )
        total = sum(v["three_s"] for v in table).sum(axis=1)
        pivot = sum(v["three_s"] for v in table if v["j"] in split.JS).sum(axis=1)
        if abs(total[0] - total[1]) > 1.0e-6:
            raise ArithmeticError("Large Born difference")
        up = weights[i] * (total[-1] - total[0])
        out[i] = dict(
            input=branch(i),
            mass=weights[i],
            length=z["length"],
            defect=defect,
            error=error,
            totals=total,
            pivot=pivot,
            extra=up,
            waves=table,
        )
    return out


def report(k, n):
    doc, data = r.load(k, n)
    t = doc["tests"][r.NAME]
    p = detail(k, n, "c")
    # Estimate the portion of the excess due to a path relative to the same
    # incident wave without its local return. The omitted 3s tail cancels.
    layer = split.layers(doc, data)
    w = layer["weight"]
    base = layer["base"] + layer["direct"].sum(axis=0)
    bare = split.pair(w * abs(base) ** 2)
    y = split.pair(w * abs(layer["amp"]) ** 2)
    masses = layer["mass"]
    e = (split.excess(y) - split.excess(bare)) * masses
    delta = t["third"]["prediction"][17] - doc["third_background"]["prediction"][17]
    for i in PAIR:
        ix = data["ids"].tolist().index(i)
        p[i].update(excess=e[ix], counts=y[ix])
    if n in (0, 4):
        tag = "atom-" + k + ("4" if n else "")
        h = np.load(r.rec.ROOT / (tag + "-3.npy"), mmap_mode="r")
        bg = doc["third_background"]["prediction"][17]
        for i in PAIR:
            np.testing.assert_allclose(
                p[i]["extra"], (h[i, 17] - bg) * p[i]["mass"], rtol=0.0, atol=1.0e-10
            )
    return dict(
        whole=delta,
        both=sum(z["extra"] for z in p.values()),
        fraction=sum(z["extra"] for z in p.values()) / delta,
        paths=p,
        events=data["ids"],
        delta_E=e,
        net_E=split.excess(layer["y"]),
        bare_E=split.excess(bare),
    )


if __name__ == "__main__":
    r.verify("pair")
    for key in sys.argv[1:]:
        k, n = key[0], int(key[1])
        out = report(k, n) if len(key) == 2 else dict(paths=detail(k, n, key[2]))
        out.update(
            code=sha(__file__),
            protocol=sha(ROOT / "pair.sha256"),
            axes=["1s", "3s", "other negative", "positive"],
        )
        save(ROOT / f"pair-{key}.json", jsonable(out))
        print(
            key,
            out.get("fraction"),
            [v["extra"] for v in out["paths"].values()],
            flush=True,
        )
