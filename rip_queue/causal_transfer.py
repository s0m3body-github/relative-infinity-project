"""Reproduce the fixed trials on all pulse lengths and completed offset settings."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import causal_library as lib
from .data import save, sha
from .g_return import jsonable

ROOT, p, snap, fr, st = lib.ROOT, lib.p, lib.snap, lib.fr, lib.st
tj = fr.tj
EXTRA = [f"{n}-{h:g}" for h in p.HS[2:] for n in (34, 36)]
MAIN = [*p.NAMES, *tj.KEYS]
CONTROLS = ["12-100", "12-50", "12-54", "12-16.5"]


class Archive:
    def __init__(self):
        self.offsets = list(snap.read(ROOT / "offsets.json")["reports"])
        self.index = list(lib.entries())
        self.cat = list(lib.entries().values())
        self.point = list(p.events())
        self.stationary = self.error = self.balance = self.remaining = 0.0
        self.saved = {}
        self.meta = {}
        self.files = {}
        dynamic = p.identity(p.events())
        for folder, file in [
            (ROOT / "library", "index.json"),
            (p.DIR, "manifest.json"),
        ]:
            index = snap.read(folder / file)
            self.files[folder.name] = sha(folder / file)
            if dynamic != (
                index["identity"]["source"]
                if file == "index.json"
                else index["identity"]
            ):
                raise ValueError("Changed inputs")
            if len(index["files"]) != 86:
                raise ValueError("Missing sector sets")
            for key, digest in index["files"].items():
                path = folder / (key + ".npz")
                if sha(path) != digest:
                    raise ValueError("Changed panel")
                with np.load(path) as a:
                    if folder != p.DIR:
                        self.saved[key] = [
                            np.repeat(a[k][:, None], len(p.WIDTHS), axis=1)
                            for k in ("counts", "third")
                        ]
                        continue
                    self.stationary = max(self.stationary, float(a["stationary"]))
                    self.balance = max(self.balance, float(a["summary"][:, :, 3].max()))
                    self.remaining = max(
                        self.remaining, float(a["summary"][:, :, 4].max())
                    )
                    self.meta[key] = a["summary"], a["stored"]
                    ix = [self.index.index(i) for i in self.point]
                    for old, k in zip(self.saved[key], ["counts", "third"]):
                        if not old.size:
                            continue
                        self.error = max(
                            self.error, np.max(abs(old[ix, 0] - a[k][:, 0]))
                        )
                        old[ix, 1:] = a[k][:, 1:]
        if self.error > 2.0e-9:
            raise ArithmeticError(("Wrong stationary panels", self.error))

    def panel(self, step):
        def counts(key):
            return self.saved[key][0][:, step]

        data = {
            k: (counts(k), self.saved[k][1][:, step] if k in ("34", "36") else None)
            for k in [*p.NAMES, *tj.tc.pc.KEYS, *self.offsets, *CONTROLS, "12-54.4"]
        }
        for h in p.HS:
            for n in (34, 36):
                y = (
                    counts(f"{n}-delta-{-h:g}")
                    + 2 * counts(str(n))
                    + counts(f"{n}-delta-{h:g}")
                ) / 4
                data[f"{n}-{h:g}"] = y, None
        spin = np.stack([counts(f"{n}-{e}") for n, e in p.SPIN], axis=1)
        for i, k in enumerate(("spin", "spin-alt")):
            data[k] = fr.tr.fs.table(spin[:, :, i]), None
        return data

    def score(self, data, mix, level, direct):
        use = dict(mix=[(self.index.index(i), w) for i, w in mix], level=level)
        r = fr.tx.evaluate({k: data[k] for k in [*MAIN, "spin-alt"]}, use, self.cat)
        r["mix"] = mix
        r["scores"].update(
            fr.tx.evaluate({k: data[k] for k in CONTROLS}, use, self.cat)["scores"]
        )
        for k in [*self.offsets, *EXTRA, "12-54.4"]:
            r["scores"][k] = st.h.read(sum(w * data[k][0][i] for i, w in use["mix"]))
        field = "original" if direct else "merged"
        if direct:
            for group, keys in (("center", p.NAMES), ("fold", tj.FOLDS)):
                r["passed"][group] = sum(r["scores"][k][field] for k in keys)
        r["nominal"] = sum(r["passed"].values()) - r["passed"]["fold"]
        r["total"] = sum(r["passed"].values())
        r["field"] = field
        for tag, keys in [("nearby", self.offsets), ("wide", EXTRA)]:
            v = [r["scores"][k][field] for k in keys]
            r[tag] = dict(sum=sum(v), full=v.count(64), minimum=min(v))
        return r


def study():
    archive = Archive()
    out = dict(
        code=sha(__file__),
        inputs=archive.files,
        checks=dict(
            stationary=archive.stationary,
            balance=archive.balance,
            remaining=archive.remaining,
            counts=archive.error,
        ),
        tests={},
    )
    fits = {
        k: snap.read(snap.source(k) / "transfer.json")["tests"][name]
        for k, name in snap.CASES.items()
    }
    for step, width in enumerate(p.WIDTHS):
        data = archive.panel(step)
        for k, t in fits.items():
            r = archive.score(data, t["mix"], t["level"], "direct" in k)
            if not step:
                if r["passed"] != t["passed"]:
                    raise ArithmeticError("Changed stationary score")
                for key, score in t["scores"].items():
                    np.testing.assert_allclose(
                        r["scores"][key]["counts"],
                        score["counts"],
                        rtol=0.0,
                        atol=2.0e-9,
                    )
            out["tests"].setdefault(k, {})[str(width)] = r
            print(k, width, r["total"], r["passed"], r["nearby"], flush=True)
    save(ROOT / "transfer.json", jsonable(out))


if __name__ == "__main__":
    study()
