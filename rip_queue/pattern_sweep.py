"""Frozen 100 eV training and transfer to every available packet and spin detector."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from . import approach_replay as ar
from . import pattern_exchange as pe
from .data import save, sha
from .g_return import jsonable

LOCAL = ar.a.ROOT / "final/live"
RECORD = Path("repo/continuity/hydrogen-approach-grid.json")
LAWS = pe.design()


def indices(shard):
    if shard not in range(5):
        raise ValueError("Invalid host partition")
    return range(shard, len(LAWS), 5)


def minima(loss):
    grid = np.linspace(-1, 1, 129)
    y = loss(grid)
    if not np.all(np.isfinite(y)):
        raise ArithmeticError("Invalid calibration")
    options = [(y[i], grid[i]) for i in (0, 64, 128)]
    for i in range(1, len(grid) - 1):
        if y[i - 1] >= y[i] < y[i + 1]:
            sol = minimize_scalar(
                lambda t: loss(np.array([t]))[0],
                bounds=(grid[i - 1], grid[i + 1]),
                method="bounded",
                options={"xatol": 1e-10},
            )
            options.extend([(y[i], grid[i]), (sol.fun, sol.x)])
    return min(options), min(t for t in options if t[1] >= 0)


def changes(packets, kernels, strengths):
    deltas = {}
    defect = 0.0
    for j, w in packets.items():
        z = pe.response(w, kernels[j], strengths)
        err = np.max(abs((abs(z + w["start"]) ** 2).sum(axis=-1) - 1))
        if not err < 1e-7:
            raise ArithmeticError("Nonconserving collision")
        deltas[j] = z
        defect = max(defect, float(err))
    return deltas, defect


def kernels(law, e, sectors=ar.laws.SECTORS):
    radial = pe.radial(law, e)
    return {j: pe.operator(law, j, radial) for j in sectors}


class Model:
    def __init__(self, folder):
        self.data = json.loads(RECORD.read_bytes())["interior"]
        paths = [
            ar.laws.donors.INPUT,
            ar.RELATIVE,
            ar.RADIAL,
            ar.f.FILE,
            ar.third_debit.FILE,
        ]
        for p in paths + [
            folder / key for key in self.data["inputs"] if key.endswith(".npz")
        ]:
            if sha(p) != self.data["inputs"][p.name]:
                raise ValueError(f"Different packet {p.name}")
        self.ions = json.loads(ar.f.FILE.read_bytes())
        self.rows = self.data["measurements"]
        self.beams = {}
        for key in self.data["beams"]:
            n, e = key.split("-")
            n, e = int(n), float(e)
            packets = ar.laws.load(folder, n, e)
            det = ar.laws.Detector(n, e, packets) if e in ar.a.BEAMS else None
            if (
                det is None
                and sha(ar.f.model.DATA / f"ion-{key}.json") != self.ions[key]["source"]
            ):
                raise ValueError("Mismatched ionization inputs")
            if det is not None:
                mask = np.array([r["priority"] for r in self.rows[f"{e:g}"]])
                np.testing.assert_array_equal(mask, (det.beam or det.det).mask)
            self.beams[key] = (n, e, packets, det)
        self.train = self.beams["34-100"][-1]
        if (
            len(self.beams) != 34
            or self.data["training_target"] != 34
            or any(
                row["channel"] != "excitation" or row["bars"] != 2
                for row in self.train.det.rows[:25]
            )
        ):
            raise ValueError("Unexpected calibration")

    def fit(self, law):
        k = kernels(law, 100)
        t = self.train
        d = t.det
        objective = ar.laws.loss_function(d.obs, d.below / 2, d.above / 2)

        def loss(points):
            delta, _ = changes(t.packets, k, points)
            amp = t.amplitudes(delta)
            intensity = (abs(amp) ** 2 @ ar.laws.readout.SPIN_WEIGHTS) * d.speed
            y = intensity[:, :, 1] + intensity[:, :, 2] + 2 * intensity[:, :, 3]
            return objective(y[:, d.ix[0][:25]])

        signed, positive = minima(loss)
        return {
            key: [float(np.sqrt(value)), float(f)]
            for key, (value, f) in (("signed", signed), ("positive", positive))
        }

    def predict(self, law, strength, details=False):
        fields = {}
        beams = {}
        for key, (n, e, packets, det) in self.beams.items():
            if e not in fields:
                fields[e] = kernels(law, e)
            delta, defect = changes(packets, fields[e], [strength])
            b = beams[key] = {"flux_defect": defect}
            if det is None:
                b.update(
                    ar.fletcher(
                        e, packets, delta, self.ions[key], self.data["fletcher"]
                    )
                )
                continue
            y = det.predict(delta)
            if details:
                ar.verify(det, delta, y)
                if e == 54.4 and n != 12:
                    b["third"] = ar.third_shell(n, packets, delta)
            errors = np.array(
                [ar.sign(r, v) for r, v in zip(self.rows[f"{e:g}"], y, strict=True)]
            )
            mask = (det.beam or det.det).mask
            b.update(prediction=y, priority=ar.summary(errors[mask]))
            if details:
                b["signed"] = errors
        pair = np.array([1.0, 2.0, 1.0]) @ np.array(
            [beams[k]["pair"] for k in ("34-55.4", "34-57", "34-58.6")]
        )
        bracket = ar.f.score(ar.f.spin.asymmetry(*pair), self.data["fletcher"]["57"])
        return {"beams": beams, "bracket": bracket}


def init(folder):
    global model
    model = Model(folder)


def run(job):
    dest, i, stamp = job
    path = dest / f"rule-{i:04d}.json"
    law = LAWS[i]
    if path.exists():
        r = json.loads(path.read_bytes())
        if r["stamp"] != stamp or r["index"] != i or r["law"] != law._asdict():
            raise ValueError("Mismatched result")
        return i
    fits = model.fit(law)
    predictions = {}
    for name, (rms, f) in fits.items():
        if name == "positive" and fits["signed"][1] == f:
            continue
        if f == 0:
            continue
        result = model.predict(law, f)
        train = result["beams"]["34-100"]["prediction"]
        errors = np.array(
            [
                ar.sign(r, v)
                for r, v in zip(model.rows["100"][:25], train[:25], strict=True)
            ]
        )
        np.testing.assert_allclose(
            np.sqrt(np.mean((2 * errors) ** 2)), rms, atol=1e-10, rtol=0
        )
        predictions[name] = result
    save(
        path,
        jsonable(
            {
                "stamp": stamp,
                "index": i,
                "law": law._asdict(),
                "fits": fits,
                "predictions": predictions,
            }
        ),
    )
    return i


def source():
    return {
        p.name: sha(p)
        for p in (
            RECORD,
            Path(__file__),
            Path(pe.__file__),
            Path(ar.__file__),
            Path(ar.laws.__file__),
        )
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("dest", type=Path)
    p.add_argument("workers", type=int)
    p.add_argument("shards", type=int, nargs="+")
    args = p.parse_args()
    args.dest.mkdir(exist_ok=True, parents=True)
    stamp = source()
    jobs = [(args.dest, i, stamp) for shard in args.shards for i in indices(shard)]
    with ProcessPoolExecutor(
        solver_workers(args.workers), initializer=init, initargs=(args.folder,)
    ) as pool:
        for count, i in enumerate(pool.map(run, jobs), 1):
            if count % 10 == 0 or count == len(jobs):
                print(f"{count}/{len(jobs)} last={i}", flush=True)
