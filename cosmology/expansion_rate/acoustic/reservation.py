"""Two future BAO bins. Separate metadata-only prediction from a single joint opening."""
from argparse import ArgumentParser
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import re

from . import distances as d

HERE = Path(__file__).parent
VERSION = "acoustic-transfer.v1"
CUT = 9.48773
PINS = {
    "reservation.md": "27bdb5c9d1848a40d0f746c17733c5129d2c0e6ae43e37c3ff321ca72f81f143",
    "distances.py": "75dde81b61760adc17bc2474ad5eb7c6fc69c957255e292aa91114a91cff25fd",
    "cmb_spa/CLASS_mean.txt": "8f98bfca392a91578c67023202fafc11f29ebe605968e8181695338bd8b14a43",
    "cmb_spa/CLASS_Cov_Mat.txt": "1cb0237a509f2b63942b8eba445d70072d1826e8f9e69774841260be296852ae",
    "cmb_spa/CLASS_MargeStats": "5d8d4003f7938aa9308ca7e29f65da2c3e8d74c65fa125a59baa1eeecd896044",
    "../../../simulator/measurement-results.csv": "81150b290093e13449cab2f2c4216d0ad62517a811fde4b91b4d7a6cec5f4b01",
}


def key(s):
    if not isinstance(s, str) or not re.search("[a-z0-9]", s.casefold()):
        raise ValueError("Missing source or group ID")
    return re.sub("[^a-z0-9]", "", s.casefold().removeprefix("https://doi.org/"))


def development():
    """Conservative identifier screen. Custodians must also review aliases and overlap."""
    for name, digest in PINS.items():
        if sha256((HERE/name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Changed development input {name}")
    deny = {"desi", "desidr2", "h0dn", "sptactplanck"}
    with (HERE/"../../../simulator/measurement-results.csv").open(newline="") as stream:
        for r in csv.DictReader(stream):
            deny.add(key(r["case"]))
            if r["source"].strip():
                deny.add(key(r["source"]))
            deny.update(key(doi) for doi in re.findall(r"10\.\d{4,9}/[^\s,;]+", r["source"]))
    return deny


def validate(meta, used):
    flags = {"independent", "unseen", "disjoint", "primary"}
    if set(meta) != flags | {"group", "sources", "redshifts"} or not all(meta[k] is True for k in flags):
        raise ValueError("Expected only design information and all four attestations")
    sources = meta["sources"]
    if not isinstance(sources, list) or not sources:
        raise ValueError("Missing survey sources")
    ids = {key(i) for i in [meta["group"], *sources]}
    if (ids & (development() | {key(i) for i in used})
            or any(i.startswith("desi") for i in ids)):
        raise ValueError("Reused or excluded source group")
    z = meta["redshifts"]
    if (not isinstance(z, list) or len(z) != 2 or any(type(v) not in (int, float) for v in z)
            or not .4 <= z[0] < z[1] <= 1.8):
        raise ValueError("Expected two increasing effective redshifts")
    return z


def forecast(z, values, covariance):
    # The law is passed two geometry fields only. No observation is present.
    h, m, r = values
    estimates, jacobian = [], []
    for redshift in z:
        for kind in ("DM", "DH"):
            p = d.distance(redshift, kind, h, m, r)
            dm = (d.distance(redshift, kind, h, m+1e-5, r)
                  - d.distance(redshift, kind, h, m-1e-5, r))/2e-5
            estimates.append(p)
            jacobian.append([-p/h, dm, -p/r])
    return dict(prediction=estimates, covariance=d.propagate(jacobian, covariance))


def prepare(meta, used=frozenset()):
    z = validate(meta, used)
    values, cov = d.calibration()
    return dict(version=VERSION, design=json.loads(json.dumps(meta)), cut=CUT,
                order=["DM1/rd", "DH1/rd", "DM2/rd", "DH2/rd"],
                local=forecast(z, *d.local_calibration(values, cov)),
                microwave=forecast(z, values, cov))


def finite(x):
    return type(x) in (float, int) and math.isfinite(x)


def factor(c):
    if (len(c) != 4 or any(len(row) != 4 for row in c)
            or any(not finite(x) or not math.isclose(x, c[j][i], rel_tol=1e-12, abs_tol=0.)
                   for i, row in enumerate(c) for j, x in enumerate(row))):
        raise ValueError("Need a finite symmetric 4 by 4 covariance")
    lower = [[0.]*4 for _ in range(4)]
    for i in range(4):
        for j in range(i+1):
            t = c[i][j] - math.fsum(lower[i][k]*lower[j][k] for k in range(j))
            if not math.isfinite(t) or (i == j and t <= 0):
                raise ValueError("Covariance must be positive definite")
            lower[i][j] = math.sqrt(t) if i == j else t/lower[j][j]
    return lower


def open_group(packet, values, covariance, used):
    """Pure scoring interface with an explicit consumed set. Use the CLI for persistence."""
    if packet != prepare(packet["design"], used):
        raise ValueError("Forecast does not reproduce from frozen inputs")
    used.update([packet["design"]["group"], *packet["design"]["sources"]])
    if len(values) != 4 or not all(map(finite, values)):
        raise ValueError("Expected all four measurements")
    factor(covariance)  # Check the survey on its own before adding calibration.
    scores = {}
    for name in ("local", "microwave"):
        model = packet[name]
        r = [p-y for p, y in zip(model["prediction"], values, strict=True)]
        total = [[covariance[i][j]+model["covariance"][i][j] for j in range(4)] for i in range(4)]
        l = factor(total)
        z = []
        for i in range(4):
            z.append((r[i]-math.fsum(l[i][j]*z[j] for j in range(i)))/l[i][i])
        cost = math.fsum(t*t for t in z)
        if not math.isfinite(cost):
            raise ValueError("Nonfinite score")
        scores[name] = dict(signed=r, covariance=total, chi2=cost, compatible=cost <= CUT)
    return scores


def consume(deposit, digest, measurements, ledger):
    """Create the opening receipt exclusively before even reading the target file."""
    raw = deposit.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError("Wrong deposited file")
    packet = json.loads(raw)
    if packet != prepare(packet["design"]):
        raise ValueError("Forecast changed")
    with ledger.open("x") as f:
        print(json.dumps(dict(deposit=digest, design=packet["design"], consumed=True)), file=f)
    raw = measurements.read_bytes()
    with ledger.open("a") as f:
        print(json.dumps(dict(target=sha256(raw).hexdigest())), file=f)
    observed = json.loads(raw)
    if observed["design"] != packet["design"] or observed["order"] != packet["order"]:
        raise ValueError("Wrong source, bins or order")
    scores = open_group(packet, observed["values"], observed["covariance"], set())
    with ledger.open("a") as f:
        print(json.dumps(scores, allow_nan=False), file=f)
    return scores


def main():
    parser = ArgumentParser(description=__doc__)
    cmd = parser.add_subparsers(dest="step", required=True)
    cmd.add_parser("prepare").add_argument("metadata", type=Path)
    opening = cmd.add_parser("open")
    opening.add_argument("deposit", type=Path)
    opening.add_argument("sha256")
    opening.add_argument("measurements", type=Path)
    args = parser.parse_args()
    if args.step == "prepare":
        result = prepare(json.loads(args.metadata.read_bytes()))
    else:
        folder = HERE.parents[2]/"build"/VERSION
        folder.mkdir(exist_ok=True, parents=True)
        result = consume(args.deposit, args.sha256, args.measurements, folder/"opening.jsonl")
    print(json.dumps(result, indent=2, allow_nan=False, sort_keys=True))


if __name__ == "__main__":
    main()
