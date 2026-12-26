"""Check the published Arb certificate with python-flint and the standard library."""
import argparse
import hashlib
import json
from pathlib import Path
from . import ball_study, spectral

HERE = Path(__file__).parent


def read(name):
    record = json.loads((HERE / name).read_text())
    for path, digest in record["sources"].items():
        if hashlib.sha256(Path(path).read_bytes()).hexdigest() != digest:
            raise ValueError(f"source mismatch: {path}")
    if record["flags"] or any(row["flags"] for row in record["results"].values()):
        raise ValueError(f"unresolved checks: {name}")
    return record


def check(fresh):
    field = read("field.json")
    record = read("certificate.json")
    rows = record["results"]
    if set(rows) != set(ball_study.PARTS):
        raise ValueError("incomplete spectral record")
    if fresh:
        # The input and transfer evaluations have no cluster or field dependencies.
        rows = {k: ball_study.evaluate(k) for k in ball_study.PARTS if k != "tests"}
    elif ball_study.evaluate("input") != rows["input"]:
        raise ArithmeticError("normalization or label mismatch")
    audit = ball_study.review(rows)
    if audit["flags"] or audit != record["audit"]:
        raise ArithmeticError("enclosures disagree with the published reduction")
    if len(audit["panels"]) != spectral.PANELS or audit["winding"] != 2:
        raise ArithmeticError("coverage")
    return dict(regenerated=fresh, input=rows["input"], winding=audit["winding"],
                panels=len(audit["panels"]), endpoints=audit["endpoints"],
                fine_field_contrast=field["audit"]["signed"]["80"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fresh", action="store_true", help="integrate every transfer again")
    print(json.dumps(check(parser.parse_args().fresh), indent=2))
