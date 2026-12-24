"""Measured returns with the independent 100 eV training held fixed."""

from functools import cache
from pathlib import Path
from ... import readout
from ..angular_exchange import heldout, exchange
from ..channel_transfer import measurements as earlier, transfer
from . import ENCOUNTER, PHASE

DATA = Path(__file__).parent / "data"


def archive(n=34, seeded=False):
    return readout.archive(
        DATA / f"crossing-{n}-{'seeded' if seeded else 'original'}.json"
    )


def result(n, radius, energy):
    if radius != 40:
        raise ValueError("The collision target has a 40 Bohr bound support")
    return readout.archive(DATA / f"n{n}-{energy:g}-d1-r8-a6.json")


def encounter():
    a = archive()
    obs = list(heldout.observations())
    panel = a["models"]["per-encounter"]["50.0"]["panel"]
    out = heldout.panel(ENCOUNTER, obs, [r["finite"] for r in panel])
    out["excitation_calibration"] = dict(
        earlier.training_record(),
        method="Median of the 25 increasing-branch rotations at 100 eV, applied once per encounter at every energy.",
    )
    out["rotation_calibration"] = dict(
        orbitals=a["orbitals"],
        seeded=a["seeded"],
        spectator="outside",
        ticks=exchange.TICKS,
        median=a["median"],
        inversions=a["training"],
    )
    for p, r, actual in zip(out["comparison"]["points"], panel, obs, strict=True):
        if any(actual[k] != r[k] for k in actual):
            raise ValueError("The archived 50 eV detector disagrees with Fig. 2(a)")
        p.update(prediction_pixels=r["pixels"], prediction_bars=r["bars"])
    return out


def same_50_protocol(old, new):
    if (old["case"], new["case"]) != ("hydrogen-contact-return-50ev", ENCOUNTER):
        return False
    if any(
        old[k] != new.get(k)
        for k in ("criterion", "source", "standard", "published_reduced_chi_squared")
    ):
        return False
    if old["comparison"]["unit"] != new["comparison"]["unit"]:
        return False
    a, b = old.get("excitation_calibration", {}), new.get("excitation_calibration", {})
    if a != earlier.training_record() or b != encounter()["excitation_calibration"]:
        return False
    cal, roots = exchange.training(transfer.TARGET, "outside")
    if new.get("rotation_calibration") != dict(
        orbitals=34,
        seeded=False,
        spectator="outside",
        ticks=exchange.TICKS,
        median=cal,
        inversions=roots,
    ):
        return False
    original = archive()["models"]["orbital"]["50.0"]["panel"]
    points, q = old["comparison"]["points"], new["comparison"]["points"]
    if not len(points) == len(q) == len(original) == 28:
        return False
    fields = (
        "setting",
        "observed",
        "observed_se",
        "observed_lower",
        "observed_upper",
        "standard",
        "standard_trace_range",
    )
    for p, v, r in zip(points, q, original, strict=True):
        if (
            any(p.get(k) != v.get(k) for k in fields)
            or abs(p["hajduch"] - r["finite"]) > 1e-12
        ):
            return False
        for kind in ("pixels", "bars"):
            if any(
                abs(x - y) > 1e-11
                for x, y in zip(p["prediction_" + kind], r[kind], strict=True)
            ):
                return False
    return True


@cache
def registered(case):
    if case == ENCOUNTER:
        return encounter()
    if case == PHASE:
        from . import phase

        return phase.report()
    raise ValueError(case)
