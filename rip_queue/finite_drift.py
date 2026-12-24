"""Which events drive the off-center ratios at 54.3943 eV?"""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
import numpy as np
from . import finite_replay as fr, two_drift as td
from .data import save, sha
from .g_return import jsonable

ROOT = fr.ROOT


def study():
    names = ["finite/free/both", "all/free/both"]
    t = json.loads((ROOT / "transfer.json").read_bytes())["tests"]
    check = json.loads((ROOT / "replay.json").read_bytes())["tests"]
    cat = fr.catalog()
    idx = sorted({i for k in names for i, w in t[k]["mix"]})
    m = fr.st.p.ds.sw.Model(fr.st.h.LIVE)
    out = dict(
        code=sha(__file__),
        replay=sha(ROOT / "replay.json"),
        events={i: cat[i] for i in idx},
        tests={},
    )
    for n in (34, 36):
        f = ROOT / "beam"
        e = 54.3943
        waves = fr.fa.pool.pb.packets(f, f, n, e, fr.fa.pool.WIDE)
        raw = fr.st.p.gd.assemble(f, n, e, waves)
        det = fr.fa.Direct(n, e, waves, m.beams[f"{n}-54.4"][-1], raw)
        base = fr.st.detector(m, f"{n}-54.4")

        def table(d):
            return np.stack([d.counts(*fr.scatter(d.packets, cat[i])) for i in idx])

        start, finish = table(base), table(det)
        for k in names:
            mix = []
            for i, w in t[k]["mix"]:
                kind, args = cat[i]
                if len(args) == 4:
                    kind += "-full" if args[0] == 1 else "-slow"
                mix.append((idx.index(i), w, kind, args))
            out["tests"].setdefault(k, {})[str(n)] = rows = {}
            for j in fr.st.h.km.ALL:
                r = td.decompose(mix, start[:, j], finish[:, j])
                np.testing.assert_allclose(
                    [r["nominal"], r["folded"]],
                    [
                        t[k]["scores"][str(n)]["prediction"][j],
                        check[k]["fresh"][f"{n}-base-{e}"]["prediction"][j],
                    ],
                    rtol=0.0,
                    atol=2e-9,
                )
                r["terms"] = [(idx[i], *args) for i, *args in r["terms"]]
                if j in (63, 65, 68):
                    print(
                        k,
                        n,
                        j,
                        r["nominal"],
                        r["folded"],
                        r["terms"][0][:2],
                        flush=True,
                    )
                rows[str(j)] = r
    save(ROOT / "drift.json", jsonable(out))


if __name__ == "__main__":
    study()
