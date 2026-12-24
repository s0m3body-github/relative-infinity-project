"""Singha et al. Table A1, white timing errors as reported for the full series."""

import sys
import numpy as np
from functools import lru_cache
from . import tracks as t, covariance as c, channels, chromatic, beam

OUTPUT = t.HERE / "weighting.npz"
# (EFAC, log10(EQUAD in seconds)). Do not reapply Cameron's factors.
NOISE = {
    "PARKES_MB20_BPSR": (0.8027, -8.9644),
    "PARKES_MB20_DFB4_FOLD": (1.1574, -6.7859),
    "PARKES_MB20_CASPSR": (1.0737, -9.4943),
    "PARKES_H-OH_DFB4_FOLD": (4.8367, -4.6016),
    "PARKES_H-OH_DFB4_SEARCH": (1.1296, -7.7312),
    "PARKES_H-OH_CASPSR": (1.0272, -6.5204),
    "PARKES_UWL_DFB4_FOLD": (0.7255, -7.5152),
    "PARKES_UWL_DFB4_SEARCH": (0.9900, -8.4321),
    "PARKES_UWL_CASPSR": (0.6788, -7.1136),
    "GBT_800MHZ_GUPPI": (1.0991, -4.9031),
    "GBT_LBAND_GUPPI": (1.1414, -8.1120),
    "GBT_LBAND_VEGAS": (1.0284, -5.2050),
    "GBT_SBAND_GUPPI": (0.9719, -4.9777),
    "GBT_SBAND_GUPPI_INCOH": (1.1602, -8.3727),
    "GBT_SBAND_VEGAS": (0.9662, -5.0230),
}


def noise(groups):
    f, l = np.array([NOISE[k] for k in groups]).T
    return f, 10.0**l


def sigma(s, groups):
    f, e = noise(groups)
    return np.hypot(s * f, e)


def table(a):
    assert set(a["group"]) == set(NOISE)
    return dict(a, weights=sigma(a["sigma"], a["group"]) / a["sigma"])


def configurations(a):
    spin, dm = channels.variations(a)
    offsets = next(x for name, x, _ in channels.settings(a) if name == "offset")
    yield "plain", None, None
    yield "offset", offsets, None
    for j in range(4):
        yield "F" + str(j + 1), np.column_stack((offsets, dm, spin[:, :j])), None
    yield "printed", offsets, spin @ channels.F + dm @ channels.DM
    yield "timed", np.column_stack((offsets, dm)), spin @ channels.F


def prepare(a):
    a = table(a)
    inputs = {k: c.calibration(a, k) for k in "LS"}
    print({k: x[-1] for k, x in inputs.items()})
    out = {}
    for source, W in [("table", None), ("shared", c.noise(inputs, 1, None))]:
        for label, x, y in configurations(a):
            print(source, label, flush=True)
            rows = t.compress(
                a, extra=x, delay=y, transform=W, scale=np.ones(len(a["mjd"]))
            )
            for key, r in rows.items():
                out[f"{source}{label}/{key}"] = r
    if OUTPUT.exists():
        with np.load(OUTPUT) as z:
            assert set(z.files) == set(out)
            for k, r in out.items():
                np.testing.assert_allclose(
                    r.T @ r, z[k].T @ z[k], atol=1.0e-6, rtol=1.0e-6
                )
    else:
        np.savez_compressed(OUTPUT, **out)


@lru_cache(maxsize=1)
def load():
    groups = {}
    with np.load(OUTPUT) as z:
        for label in z.files:
            key, case = label.split("/")
            groups.setdefault(key, {})[case] = z[label]
    return groups


def packet(law, shape, radius):
    return chromatic.packet(law, shape, radius, load=load)


def reduce(packets):
    return chromatic.reduce(packets, "weighting", load)


if __name__ == "__main__":
    if sys.argv[1:] == ["prepare"]:
        with np.load(t.BUILD / "arrivals.npz") as data:
            prepare(dict(data))
    else:
        beam.dispatch("weighting", packet, reduce)
