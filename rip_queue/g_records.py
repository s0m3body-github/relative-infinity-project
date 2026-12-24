"""Wave identities and common detector construction for the g channel test."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from pathlib import Path
from types import SimpleNamespace
import json
import numpy as np
from quantum.electron_current.collision_light.response.material_channels import born
from . import g_return_wave as w, bridge_full as f
from .data import sha, save
from .g_return import jsonable

ROOT = Path("build/g-channel")
g, cs, c = w.g, f.cs, f.c
gen = g.a.generate
read = c.read
COMMON = "joint/0.0/merged/1846"
SECTORS = range(1, 17)


def frozen():
    for file in ("frozen", "third"):
        for line in (ROOT / (file + ".sha256")).read_text().splitlines():
            digest, name = line.split()
            if sha(name) != digest:
                raise ValueError(f"Changed input {name}")
    out = read(cs.ROOT / "confirm.json")["tests"]
    t = read(f.ROOT / "joint-LH.json")["tests"]["1718/merged"]
    out[COMMON] = dict(mix=t["trial"], level=t["level"], scores=t["scores"])
    return out


def path(k, j, size):
    if k not in ("A", "H") or j not in range(113) or size not in (0, 4):
        raise ValueError((k, j, size))
    if size:
        if j in SECTORS:
            return ROOT / "low" / f"{k}4-{j}.npz"
        return ROOT / ("outside" if j > 32 else "upper") / f"{k}-{j}.npz"
    if k == "A":
        return f.m.tp.full.path(cs.st.ROOT / "full", 34, "p2", 54.4, j)
    return f.wavefile(k, j) if j in SECTORS else c.path(k, j)


def control(k):
    return ROOT / "low" / f"{k}0-6.npz"


def sector(k, j, size):
    file = path(k, j, size)
    if size:
        if j in SECTORS:
            return w.read(file, k, j)
        return g.read(file, k, j)
    if k == "H" and j in SECTORS:
        return c.w.read(file, k, j)
    if k == "A" and j not in SECTORS:
        t = read(file)
        if (t["energy"], t["J"]) != (54.4, j):
            raise ValueError("Wrong wave")
        return dict(
            start=np.array([[complex(*r[s]) for r in t["open"]] for s in (2, 3)]),
            labels=np.array([r[:2] for r in t["open"]]),
            defect=t["defect"],
        )
    return c.packet(k, j)


def check_six(k, repeat=True):
    z = sector(k, 6, 4)
    q = (
        np.pi
        * 13
        / c.KI2
        * (
            c.WEIGHT
            @ (abs(z["start"][:, z["labels"][:, 0] == z["visible"][2]]) ** 2).sum(
                axis=1
            )
        )
    )
    v = read(f.ROOT / "g.json")["tests"][k]["4"]
    err = abs(q - v)
    if err >= 1.0e-8:
        raise ArithmeticError(("J6", err))
    checks = dict(q=q, gmres=v, error=err)
    if k == "H":
        x = read(f.ROOT / "gprobe" / "H-4.json")
        np.testing.assert_array_equal([r[:2] for r in x["columns"]], z["labels"])
        a = np.array([[complex(*s) for s in r[2]] for r in x["columns"]]).T
    else:
        x = read(f.ROOT / "probes" / "g.json")
        a = np.zeros_like(z["start"])
        for i, l, spins, first in x["columns"]:
            idx = list(map(tuple, z["labels"])).index((i, l))
            a[:, idx] = [complex(*s) for s in spins]
        mask = np.isin(z["labels"][:, 0], z["visible"])
        z = dict(start=z["start"][:, mask])
        a = a[:, mask]
    checks["amplitudes"] = float(np.max(abs(a - z["start"])))
    if checks["amplitudes"] >= 1.0e-7:
        raise ArithmeticError(checks)
    if repeat:
        orig = sector(k, 6, 0)
        new = w.read(control(k), k, 6, 0)
        np.testing.assert_array_equal(orig["labels"], new["labels"])
        checks["repeat"] = {
            u: float(np.max(abs(new[u] - orig[u]))) for u in ["start", "outgoing"]
        }
        if max(checks["repeat"].values()) >= 1.0e-7:
            raise ArithmeticError(checks)
        checks["control"] = sha(control(k))
    return checks


def assemble(k, which):
    if which not in ("base", "middle", "full"):
        raise ValueError(which)
    number = 34 if k == "A" else 36
    size = 4 if which == "full" else 0
    cfg = g.config(k, size)
    direct = json.loads(json.dumps(born.calculate(number, ROOT, config=cfg)))
    info = gen.low_target(max(cfg.inner, cfg.bound_radius))
    inputs = dict(files={}, methods={}, counts=cfg.counts, defect=0.0, born_error=0.0)
    blocks, rows, packets = {}, {}, {}
    if which != "base":
        inputs["independent"] = check_six(k, which == "full")
    if k == "A" and which != "full":
        # Verify the original 113 inputs before using a subset in a hybrid.
        old = f.m.detector("34-p2")
    for j in range(113):
        num = 4 if which == "middle" and j in c.JS else size
        z = sector(k, j, num)
        file = path(k, j, num)
        inputs["files"][str(j)] = [str(file), sha(file)]
        if "visible" in z:
            np.testing.assert_array_equal(z["visible"], gen.LOW)
            if num == size:
                np.testing.assert_allclose(
                    z["orbitals"], info["spectrum"], rtol=0.0, atol=2.0e-10
                )
            else:
                np.testing.assert_allclose(
                    z["orbitals"][: len(gen.TARGET)],
                    info["spectrum"],
                    rtol=0.0,
                    atol=2.0e-10,
                )
        channels = g.a.scattering.channel_list(gen.TARGET, j)
        limit = gen.TARGET[0].energy + 54.4 / g.a.readout.HARTREE_EV
        opened = [(i, l) for i, l in channels if gen.TARGET[i].energy < limit]
        np.testing.assert_array_equal(z["labels"][: len(opened)], opened)
        if num == size:
            assert len(z["labels"]) == len(opened)
        defect = np.max(abs((abs(z["start"]) ** 2).sum(axis=1) - 1))
        if "defects" in z:
            defect = max(defect, max(z["defects"]))
        if not defect < 1.0e-7:
            raise ArithmeticError((k, j, defect))
        inputs["defect"] = max(defect, inputs["defect"])
        if j in SECTORS:
            packets[j] = z
        if "methods" in z:
            if (j > 32) != all(v == "no-exchange" for v in z["methods"]):
                raise ArithmeticError("Exchange policy")
        inputs["methods"][j] = dict(
            open=len(z["labels"]),
            defect=defect,
            solver=(
                list(z["methods"])
                if "methods" in z
                else ("probes" if j in SECTORS else "archived")
            ),
        )
        idx = {tuple(row): i for i, row in enumerate(z["labels"])}
        block = blocks[j] = []
        for a, l, first in direct["born"][str(j)]:
            i = idx[a, l]
            block.append((a, l, z["start"][:, i], first))
            if "born" in z:
                inputs["born_error"] = max(
                    inputs["born_error"], abs(z["born"][i] - 1j * first)
                )
        if "born" in z:
            columns = f.t.columns(z, j)
        else:
            assert k == "A"
            columns = old.run["partials"]["54.4"][str(j)]["columns"]
        rows[str(j)] = dict(columns=columns)
    if inputs["born_error"] > 1.0e-9:
        raise ArithmeticError("Different incident Born amplitudes")
    raw = dict(
        settings=dict(lmax=112, inner=cfg.inner), target=info, partials={"54.4": rows}
    )
    proto = f.m.tp.gp.fm.rb.ks.law
    original = proto.inv.beam(proto.donors.INPUT, str(number), 16)
    d = cs.fr.fa.Direct(number, 54.4, packets, original, raw)
    return SimpleNamespace(d=d, direct=direct, blocks=blocks, inputs=inputs)


if __name__ == "__main__":
    for key in "AH":
        if path(key, 6, 4).exists():
            print(key, check_six(key, control(key).exists()), flush=True)
