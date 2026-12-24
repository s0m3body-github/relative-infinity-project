"""Extract documented public measurements to portable CSV. Run on the pinned editions in README."""

import argparse
import csv
import pickle
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

OUT = Path(__file__).resolve().parent / "inputs"
ALLOWED = {
    "pandas.core.frame": {"DataFrame"},
    "pandas.core.internals.managers": {"BlockManager"},
    "pandas._libs.internals": {"_unpickle_block"},
    "numpy.core.multiarray": {"_reconstruct"},
    "numpy": {"ndarray", "dtype"},
    "builtins": {"slice"},
    "pandas.core.indexes.base": {"_new_Index", "Index"},
    "pandas.core.indexes.range": {"RangeIndex"},
}


class ArchivedTable(pickle.Unpickler):
    def find_class(self, module, name):
        if name not in ALLOWED.get(module, set()):
            raise ValueError(f"Unexpected archive class {module}.{name}")
        return super().find_class(module, name)


def read_table(path):
    with path.open("rb") as stream:
        return ArchivedTable(stream).load()


def prepare(raw, out):
    out.mkdir(exist_ok=True, parents=True)
    for path, field in [("widths.csv", "widths"), ("dispersion.csv", "scatter")]:
        rows = []
        for b in "griz" if field == "widths" else "riz":
            if field == "widths":
                t = read_table(raw / "white" / f"{b}BAND_pickled_data")
                rows.extend(
                    (int(r.CID), b, r.z, r.Width, r.Width_err) for r in t.itertuples()
                )
                header = ["cid", "band", "z", "width", "error"]
            else:
                t = read_table(raw / "white" / f"power_dispersion_pickle_{b}")
                for exponent, col in zip(np.linspace(-1, 2, t.shape[1]), t.T):
                    rows.append(
                        (
                            b,
                            exponent,
                            np.count_nonzero(col > 0),
                            np.median(col[col > 0]),
                        )
                    )
                header = ["band", "exponent", "n_positive", "median_scatter"]
        with (out / path).open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(header)
            w.writerows(rows)

    m = pd.read_csv(raw / "meta.csv", low_memory=False)
    m = m[(m.IDSURVEY == 10) & (m.PROBCC_BEAMS < 0.5)].copy()
    m["cid"] = m.CID.astype(int)
    with fits.open(raw / "HEAD.FITS.gz") as h:
        head = h[1].data
        types = dict(zip(np.asarray(head["SNID"]).astype(int), head["SNTYPE"]))
    m["spec_ia"] = m.cid.map(types) == 1
    m = m.rename(
        columns={
            "zHEL": "z",
            "PKMJD": "peak",
            "HOST_LOGMASS": "mass",
            "PROBCC_BEAMS": "pcc",
        }
    )
    m[["cid", "z", "peak", "mass", "pcc", "spec_ia"]].to_csv(
        out / "events.csv", index=False
    )
    p = pd.read_csv(raw / "LC.gz", sep=r"\s+", comment="#")
    p = p[(p.DATA_MODEL == 1) & (p.SNID.isin(m.cid))].copy()
    p = p.rename(
        columns={
            "SNID": "cid",
            "MJD": "mjd",
            "FLUXCAL": "flux",
            "FLUXCALERR": "error",
            "BAND": "band",
        }
    )
    p[["cid", "band", "mjd", "flux", "error"]].to_csv(
        out / "photometry.csv.gz",
        index=False,
        compression={"method": "gzip", "mtime": 0},
    )
    print(len(m), "events;", len(p), "observations")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("raw", type=Path)
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args()
    prepare(args.raw, args.out)
