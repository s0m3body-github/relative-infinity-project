"""Use the same contact schedule, energy profile and 100 eV data at each detector."""

from functools import cache
from ... import readout, records
from .. import mixture, original
from ..channel_transfer import compact, measurements as instruments, transfer
from . import exchange


@cache
def prediction(energy, angle, path):
    return readout.intensities(exchange.model(path, "outside"), energy, angle)


def report(observable):
    path = transfer.TARGET
    if observable == "orbitals":
        r = instruments.orbitals(prediction)
    elif observable == "correlation":
        r = records.corrected(path, prediction)
    elif observable in ("excitation", "ratio"):
        r = records.collision(observable, path, prediction, each_angle=True)
        cal = exchange.training(path, "outside")[0]
        r["return_angle_100"] = cal
        r["return_envelopes"] = instruments.calibration_bands(
            r["comparison"]["points"],
            observable,
            readout.archive(path),
            cal,
            exchange.directions(path, "outside"),
            compact.orbital_angle,
        )
        if observable == "ratio":
            r["molecular_reductions"] = list(original.reductions(path, prediction))
    else:
        raise ValueError(f"Unknown collision instrument {observable}")
    if observable != "orbitals":
        r["source"] += ", " + mixture.SOURCE
    r["case"] = "hydrogen-contact-return-" + observable
    r["excitation_calibration"] = instruments.training_record()
    return r
