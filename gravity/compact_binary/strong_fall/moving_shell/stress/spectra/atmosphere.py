"""Air-wavelength Eddington fluxes from the published Warwick ELM hydrogen grid."""

import re
import tarfile
from urllib.request import urlopen

import numpy as np
from scipy.interpolate import RegularGridInterpolator

URL = "https://warwick.ac.uk/fac/sci/physics/research/astro/people/tremblay/modelgrids/grid_elm_new.tar.gz"


def load(out):
    cache = out / "atmospheres.npz"
    if not cache.exists():
        archive = out / "grid_elm_new.tar.gz"
        if not archive.exists():
            with urlopen(URL, timeout=90) as f:
                archive.write_bytes(f.read())
        gs = []
        grids = []
        with tarfile.open(archive) as tar:
            for logg in np.arange(4.5, 8.01, 0.25):
                raw = (
                    tar.extractfile(f"{round(logg*100):03d}_ELM_new")
                    .read()
                    .decode("ascii")
                )
                blocks = raw.split(" Effective temperature =")
                w = np.fromstring(blocks[0], sep=" ")[1:]
                ts = []
                spectra = []
                for b in blocks[1:]:
                    header, body = b.split("\n", 1)
                    t = float(header.split()[0])
                    if not 6500 <= t <= 25000:
                        continue
                    body = re.sub(r"(?<=\d)([+-]\d{3})(?=\s|$)", r"E\1", body)
                    spec = np.fromstring(body, sep=" ")
                    if len(spec) != len(w):
                        raise ValueError("Incomplete model spectrum")
                    spectra.append(spec)
                    ts.append(t)
                gs.append(logg)
                grids.append(spectra)
        np.savez_compressed(
            cache,
            wave=w,
            temperatures=ts,
            gravities=gs,
            flux=np.array(grids).transpose(1, 0, 2),
        )
    arr = np.load(cache)
    return arr["wave"], arr["temperatures"], arr["gravities"], arr["flux"]


def interpolate(temps, gravities, models):
    return RegularGridInterpolator((temps, gravities), models, bounds_error=True)
