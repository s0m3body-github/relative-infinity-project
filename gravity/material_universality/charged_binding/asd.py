"""Rebuild the electronic shell table from NIST ASD successive ionization thresholds."""

import argparse
import csv
import hashlib
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

ELEMENTS = {"Be": 4, "Al": 13, "K": 19, "Ti": 22, "V": 23, "Rb": 37, "Rh": 45, "Pt": 78}


def normalize(directory, output, fetch=False):
    directory.mkdir(parents=True, exist_ok=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    records = []
    sources = []
    flags = {"": "unbracketed", "[": "semi-empirical", "(": "theoretical"}
    for symbol, number in ELEMENTS.items():
        query = urlencode(
            {
                "spectra": symbol,
                "units": 1,
                "format": 2,
                "order": 0,
                "at_num_out": "on",
                "sp_name_out": "on",
                "ion_charge_out": "on",
                "e_out": 0,
                "unc_out": "on",
                "biblio": "on",
            }
        )
        url = "https://physics.nist.gov/cgi-bin/ASD/ie.pl?" + query
        path = directory / (symbol + ".csv")
        if fetch:
            with urlopen(url, timeout=40) as response:
                path.write_bytes(response.read())
        records_for_element = []
        with path.open(newline="") as file:
            for row in csv.DictReader(file):
                values = {
                    k: v.removeprefix('="').removesuffix('"')
                    for k, v in row.items()
                    if k and v is not None
                }
                if not values["At. num"].isdigit():
                    continue
                assert int(values["At. num"]) == number
                error = next(
                    v for k, v in values.items() if k.startswith("Uncertainty")
                )
                records_for_element.append(
                    {
                        "element": symbol,
                        "Z": number,
                        "charge": int(values["Ion Charge"]),
                        "energy_eV": values["Ionization Energy (eV)"],
                        "quoted_uncertainty_eV": error,
                        "flag": flags[values["Prefix"]],
                        "refs": values["References"],
                    }
                )
        assert [r["charge"] for r in records_for_element] == list(range(number))
        records.extend(records_for_element)
        sources.append((symbol, hashlib.sha256(path.read_bytes()).hexdigest(), url))
    with output.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=records[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    return sources


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--download", action="store_true")
    args = parser.parse_args()
    for source in normalize(args.directory, args.out, args.download):
        print(*source, sep="\t")
