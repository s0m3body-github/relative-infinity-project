"""Recover the sightline, the companion's point-source photometry and each filter."""

import csv
from urllib.parse import urlencode
from urllib.request import urlopen

from ..optical import GAIA_TAP

SDSS_QUERY = """select top 1 p.objid,p.ra,p.dec,p.psfMag_u,p.psfMagErr_u,p.psfMag_g,p.psfMagErr_g,p.psfMag_r,p.psfMagErr_r,p.psfMag_i,p.psfMagErr_i,p.psfMag_z,p.psfMagErr_z,p.clean from PhotoObj p join dbo.fGetNearbyObjEq(57.18182,4.53658,0.07) n on p.objid=n.objid order by n.distance"""
PS_COLUMNS = ["objID", "raMean", "decMean", "nDetections"] + [
    b + k for b in "grizy" for k in ("MeanPSFMag", "MeanPSFMagErr")
]
GAIA_ID = "3273288485744249344"
GAIA_QUERY = "SELECT * FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',57.18182,4.53658,0.0011111111))"
DUST_URL = "https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust?" + urlencode(
    dict(locstr="57.18182 +4.53658 equ j2000", regSize=5)
)
ELM_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/557/A19/elm&-out.max=10000"


def retrieve(out):
    urls = {
        "elm.tsv": ELM_URL,
        "sdss-psf.csv": "https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch?"
        + urlencode(dict(cmd=SDSS_QUERY, format="csv")),
        "ps1.csv": "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?"
        + urlencode(
            dict(
                ra=57.18182,
                dec=4.53658,
                radius=4 / 3600,
                columns="[" + ",".join(PS_COLUMNS) + "]",
            )
        ),
        "gaia-dr4-cone.csv": GAIA_TAP
        + "?"
        + urlencode(
            dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=GAIA_QUERY)
        ),
        "dust.xml": DUST_URL,
    }
    base = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/"
    forced = ["objID"] + [
        b + k
        for b in "grizy"
        for k in ("nTotal", "nIncPSFFlux", "FPSFFlux", "FPSFFluxErr", "FPSFFluxStd")
    ]
    for filename, table, cols in [
        ("forced_mean.csv", "forced_mean", forced),
        ("mean.csv", "mean", ["objID"] + [b + "MeanPSFMagNpt" for b in "grizy"]),
    ]:
        urls[filename] = (
            base
            + table
            + ".csv?"
            + urlencode(
                dict(objID="113440571818424261", columns="[" + ",".join(cols) + "]")
            )
        )
    for survey, system, bands in [
        ("sdss", "SLOAN/SDSS", "ugriz"),
        ("ps1", "PAN-STARRS/PS1", "grizy"),
    ]:
        for band in bands:
            urls[f"filters/{survey}-{band}.xml"] = (
                "https://svo2.cab.inta-csic.es/theory/fps/fps.php?"
                + urlencode(dict(ID=system + "." + band))
            )
    for name, url in urls.items():
        dest = out / name
        dest.parent.mkdir(exist_ok=True, parents=True)
        if not dest.exists():
            with urlopen(url, timeout=60) as f:
                dest.write_bytes(f.read())


def photometry(out):
    with (out / "sdss-psf.csv").open() as f:
        (sdss,) = csv.DictReader(line for line in f if not line.startswith("#"))
    with (out / "ps1.csv").open() as f:
        (ps,) = [r for r in csv.DictReader(f) if r["objID"] == "113440571818424261"]
    if (
        sdss["objid"] != "1237670015667142896"
        or sdss["clean"] != "1"
        or int(ps["nDetections"]) != 48
    ):
        raise ValueError("Check the crossmatch and published quality flags")
    result = []
    for survey, row, bands in [("sdss", sdss, "ugriz"), ("ps1", ps, "grizy")]:
        for b in bands:
            mag, err = (
                ("psfMag_" + b, "psfMagErr_" + b)
                if survey == "sdss"
                else (b + "MeanPSFMag", b + "MeanPSFMagErr")
            )
            result.append((survey, b, float(row[mag]), float(row[err])))
    return result
