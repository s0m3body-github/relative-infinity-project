"""Retrieve J0651 optical measurements by sky position or published object identifier."""

import argparse
import csv
import xml.etree.ElementTree as ET
from hashlib import sha256
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

HERE = Path(__file__).parent
ID = "142481028889298349"
SDSS = "https://dr17.sdss.org/sas/dr17/sdss/spectro/redux/26/spectra/2694/spec-2694-54199-0528.fits"
HASH = "4f55a02a4f8b857eb22b2086e39bc1d8855000dfa68a80bff38233f0d32eabdf"


def query_urls():
    urls = {
        "sdss.fits": SDSS,
        "brown11.pdf": "https://lweb.cfa.harvard.edu/~wbrown/Files/j0651.pdf",
        "brown2012.tsv": "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
        + urlencode(
            {
                "-source": "J/ApJ/889/49/table1",
                "ID": "J0651+2844",
                "-out.max": 1000,
                "-out.all": "1",
            }
        ),
    }
    for release in ("gaiadr3", "gaiadr4"):
        q = f"SELECT TOP 4 * FROM {release}.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',102.88891,28.73982,0.001))"
        urls[release + ".csv"] = (
            "https://gea.esac.esa.int/tap-server/tap/sync?"
            + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q))
        )
    for table in ("forced_mean", "detection"):
        urls["ps1-" + table + ".csv"] = (
            "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/"
            + table
            + ".csv?"
            + urlencode(
                dict(ra="102.88891", dec="28.73982", radius="0.0007", pagesize=1000)
            )
        )
    sql = {
        "field": "select top 1 f.* from Field f where run=6581 and camcol=4 and field=143",
        "sdss-psf": "select top 1 cast(p.objID as varchar(20)) as objID,p.ra,p.dec,p.clean,p.psfMag_u,p.psfMag_g,p.psfMag_r,p.psfMag_i,p.psfMag_z,p.psfMagErr_u,p.psfMagErr_g,p.psfMagErr_r,p.psfMagErr_i,p.psfMagErr_z,p.fieldID from dbo.fGetNearbyObjEq(102.88891,28.73982,0.07) n join PhotoObj p on p.objid=n.objid order by n.distance",
    }
    for tag, q in sql.items():
        urls[tag + ".csv"] = (
            "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch?"
            + urlencode(dict(cmd=q, format="csv"))
        )
    for band in "gr":
        urls[f"gmos-{band}.xml"] = (
            "https://svo2.cab.inta-csic.es/theory/fps/fps.php?"
            + urlencode({"ID": f"Gemini/GMOS-N.{band}"})
        )
    return urls


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(l for l in f if not l.startswith("#")))


def write(path, headers, values):
    with path.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(headers)
        w.writerows(values)


def extract(out):
    for band in "gr":
        doc = ET.parse(out / f"gmos-{band}.xml")
        if not any(
            item.get("value") == f"Gemini/GMOS-N.{band}"
            for item in doc.findall(".//{*}PARAM")
        ):
            raise ValueError(f"Unexpected Gemini {band} filter profile")
        data = [[v.text for v in row] for row in doc.findall(".//{*}TR")]
        if len(data) < 3:
            raise ValueError("Missing filter transmission")
        write(out / f"gmos-{band}.csv", ["wave_A", "throughput"], data)
    if sha256((out / "sdss.fits").read_bytes()).hexdigest() != HASH:
        raise ValueError("SDSS spectrum edition differs")
    rv = []
    for line in (out / "brown2012.tsv").read_text().splitlines():
        c = [x.strip() for x in line.split("\t")]
        if len(c) == 5 and c[1] == "J0651+2844":
            rv.append(c[2:])
    if len(rv) != 78:
        raise ValueError("Incomplete primary velocities")
    write(out / "mmt-2012.csv", ["hjd_minus_2450000", "velocity_kms", "error_kms"], rv)
    det = [r for r in rows(out / "ps1-detection.csv") if r["objID"] == ID]
    if len(det) != 72:
        raise ValueError("Unexpected PS1 image count")
    keys = [
        "objID",
        "detectID",
        "filterID",
        "obsTime",
        "expTime",
        "psfFlux",
        "psfFluxErr",
        "psfQfPerfect",
        "infoFlag",
        "infoFlag2",
        "infoFlag3",
    ]
    write(out / "ps1-epochs.csv", keys, [[r[k] for k in keys] for r in det])
    (forced,) = [r for r in rows(out / "ps1-forced_mean.csv") if r["objID"] == ID]
    (psf,) = rows(out / "sdss-psf.csv")
    (field,) = rows(out / "field.csv")
    if (
        psf["fieldID"] != field["fieldID"]
        or psf["clean"] != "1"
        or psf["objID"] != "1237673739933385986"
    ):
        raise ValueError("SDSS field or source identification failed")
    write(
        out / "survey-fluxes.csv",
        ["survey", "band", "quantity", "value", "sd", "field_mjd"],
        [
            [
                "sdss",
                b,
                "asinh_mag",
                psf["psfMag_" + b],
                psf["psfMagErr_" + b],
                field["mjd_" + b],
            ]
            for b in "ugriz"
        ]
        + [
            [
                "ps1",
                b,
                "forced_Jy",
                forced[b + "FPSFFlux"],
                forced[b + "FPSFFluxErr"],
                "",
            ]
            for b in "grizy"
        ],
    )
    ast = []
    for release in ("gaiadr3", "gaiadr4"):
        (r,) = rows(out / (release + ".csv"))
        if r["source_id"] != "887586156003183744":
            raise ValueError("Gaia source mismatch")
        ast.append(
            [
                release,
                *[
                    r[k]
                    for k in (
                        "source_id",
                        "parallax",
                        "parallax_error",
                        "ruwe",
                        "visibility_periods_used",
                    )
                ],
                r.get("tentative_parallax_bias", ""),
            ]
        )
    write(
        out / "gaia.csv",
        [
            "release",
            "source_id",
            "parallax_mas",
            "error_mas",
            "ruwe",
            "visibility_periods",
            "tentative_bias_mas",
        ],
        ast,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    for name, url in query_urls().items():
        dest = a.out / name
        if not dest.exists():
            with urlopen(url, timeout=60) as response:
                raw = response.read()
            temp = dest.with_suffix(dest.suffix + ".tmp")
            temp.write_bytes(raw)
            temp.replace(dest)
    extract(a.out)
