"""Both Fletcher reductions including the 3.2 eV bracket and the 147 eV sensitivity."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)
import json
import numpy as np
from . import packet_study as st, packet_joint as joint, flight_scores as fs
from .data import save, sha
from .g_return import jsonable


def pairs(m, key, waves, spec, coupled):
    e = m.beams[key][1]
    shapes, law = spec[:, :2].astype(int).T
    ids, ix = np.unique(shapes, return_inverse=True)
    bank = (st.donor.Coupled if coupled else st.Bank)(waves, ids)
    weight = np.pi * (2 * np.arange(113) + 1) * st.pr.es.HARTREE / (2 * e)
    ion = np.array(m.ions[key]["ion"])
    alt = ion.copy()
    select = np.flatnonzero(bank.ion)
    blocks = np.repeat(list(waves), np.diff(bank.offsets))[select]
    base = abs(bank.b[:, select]) ** 2
    for j in waves:
        alt[j] = base[:, blocks == j].sum(axis=1)
    if key != "36-147":
        np.testing.assert_allclose(alt, ion, atol=1.0e-8, rtol=0.0)
        ion = alt
    baseline = weight @ np.stack([ion, alt])
    out = []
    for k in range(0, len(ix), 384):
        s = slice(k, k + 384)
        z = bank.change(ix[s], law[s], spec[s, 2], select)
        diff = (abs(z + bank.b[:, select]) ** 2 - base) @ weight[blocks]
        out.append(baseline + diff[:, None, :])
    return np.concatenate(out)


def study(root):
    m = st.p.ds.sw.Model(st.h.LIVE)
    old, g = joint.original()
    replay = json.loads((root / "replay.json").read_bytes())
    all_pairs = []
    for n, e in fs.fm.spin.KEYS:
        key = f"{n}-{e}"
        waves = st.p.fa.pool.pb.packets(st.h.LIVE, st.h.EXTRA, n, e, st.p.fa.pool.WIDE)
        prior = []
        for event in old:
            delta, rel, _ = st.p.scatter(waves, *event)
            prior.append(st.p.fa.pair(m, key, waves, delta, rel))
        parts = [np.stack(prior)]
        for coupled, dir in [(False, root), (True, root / "coupled")]:
            with np.load(dir / "nominal/34.npz") as data:
                parts.append(pairs(m, key, waves, data["spec"], coupled))
        both = np.concatenate(parts)
        test = sum(w * both[i] for i, w, *_ in replay["mix"])
        expected = replay["results"]["beams"][key]
        np.testing.assert_allclose(test[0], expected["pair"], rtol=0.0, atol=2.0e-9)
        if key == "36-147":
            np.testing.assert_allclose(
                test[1], expected["packet"]["pair"], rtol=0.0, atol=2.0e-9
            )
        all_pairs.append(both)
        print(key, np.max(abs(both[:, 0] - both[:, 1])), flush=True)
    y = np.stack(all_pairs, axis=1)
    out = root / "spin.npz"
    np.savez(out, pairs=y, counts=fs.table(y[:, :, 0]), alternate=fs.table(y[:, :, 1]))
    save(
        root / "spin.json",
        jsonable(
            dict(
                code=sha(__file__),
                output=sha(out),
                labels=fs.spin_labels(),
                replay=sha(root / "replay.json"),
            )
        ),
    )


if __name__ == "__main__":
    study(st.ROOT)
