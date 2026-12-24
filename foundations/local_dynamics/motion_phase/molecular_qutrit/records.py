"""Decode the deposited Yb echo replicates and the two final pulse frames."""

import hashlib
from fractions import Fraction as F
from pathlib import Path
from statistics import mean
from zipfile import ZipFile

from quantum.electron_current.hajduch_electron_current import conj, mul

ARCHIVE = Path(__file__).with_name("Tomography_experimental_data.zip")
SHA256 = "f0361f9b9b52d1d988f99c2b4fad87e07d8402ee4dab9b842b44f93748bed020"
STATES = ("0", "1", "2", "01", "12")
PAIRS = ((0, 1), (0, 2), (1, 2))


def echoes():
    if hashlib.sha256(ARCHIVE.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Unexpected tomography archive")
    rows = {}
    with ZipFile(ARCHIVE) as z:
        for name in z.namelist():
            if not name.endswith(".txt"):
                continue
            folder, channel = name.split("/Data/")[1].rsplit("/", 1)
            rows.setdefault(folder, {})[channel[:-4]] = tuple(
                F(x) for x in z.read(name).decode().strip().split(",")
            )
    return rows


def calibrated():
    rows = echoes()
    th = rows["Thermal_state"]
    reference01 = mean(th["0011"])
    reference12 = mean(th["1122"]) / F("1.083")
    initial = rows["Initial_states/basis state (0)"]
    d = mean(initial["0011"]) / reference01
    e = mean(initial["1122"]) / reference12
    # Smallest scale that makes the initialized populations nonnegative.
    alpha = max(d + 2 * e, d - e, -2 * d - e)
    return {
        folder: {
            channel: tuple(
                x / (reference01 if "0" in channel else reference12) / alpha
                for x in vals
            )
            for channel, vals in rec.items()
        }
        for folder, rec in rows.items()
    }


def folder(state, route):
    label = (
        f"({state})" if len(state) == 1 else f"superposition ({state[0]})-i({state[1]})"
    )
    if route == "initial":
        return "Initial_states/" + ("basis state " if len(state) == 1 else "") + label
    if route == "plain":
        return "QFT/Initial state " + label
    return f"Refocused_QFT/Initial state {label}/{route}"


def components(q, route):
    """Apply the archive's population permutations and signed coherence maps.

    q contains dimensionless echo means. Keep absent pairs absent.
    """
    d, e = q["0011"], q["1122"]
    raw = ((1 + 2 * d + e) / 3, (1 - d + e) / 3, (1 - d - 2 * e) / 3)
    z = {}
    for pair, prefix in zip(PAIRS, ("0110", "0220", "1221")):
        if prefix + "_Re" in q:
            z[pair] = q[prefix + "_Re"] / 2, q[prefix + "_Im"] / 2
    if route == "A":
        return (raw[1], raw[0], raw[2]), {
            (0, 1): conj(z[0, 1]),
            (0, 2): mul((0, -1), z[1, 2]),
        }
    if route == "B":
        return (raw[0], raw[2], raw[1]), {
            (1, 2): conj(z[1, 2]),
            (0, 2): mul((0, 1), z[0, 1]),
        }
    return raw, z
