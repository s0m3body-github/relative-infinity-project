"""Verify satellite receipts and extract the held angular readings of the winner."""

import itertools
import json
from pathlib import Path

from .data import save, sha


ROOT = Path("build/brain-compute/satellites")


def score(host):
    release = (ROOT / f"{host}.release").read_text().strip()
    directory = ROOT / release / host
    result = json.loads((directory / "summary.json").read_bytes())
    protocol = result["protocol"]
    if (result["release"], result["host"], result["input_manifest"]) != (
        release, host, sha(ROOT / "inputs/manifest.json")
    ):
        raise ValueError(f"{host} release or input mismatch")
    records = [json.loads(p.read_bytes()) for p in directory.glob(f"{protocol}-*.json")]
    expected = set(itertools.product(
        [protocol], ("spin-exchange", "spin-node", "triplet-node", "angular-gradient"),
        (1, 2, 4, 8), range(16)
    ))
    if {tuple(r["job"]) for r in records} != expected or len(records) != len(expected):
        raise ValueError("Missing or repeated search shard")
    for r in records:
        if r["release"] != release or r["trials"] != result["samples_per_shard"]:
            raise ValueError("Inconsistent shard receipt")
    for name, winner in result["winners"].items():
        group = [r for r in records if f"{r['job'][1]}-{r['job'][2]}" == name]
        if min(group, key=lambda r: (r["score"], r["job"][3])) != winner:
            raise ValueError("Winner differs from its search receipts")
    name = min(result["winners"], key=lambda n: (result["winners"][n]["score"], n))
    if name != result["selected_by_training"]:
        raise ValueError("Recorded selection differs from the training-score ranking")
    winner = result["winners"][name]
    family = winner["job"][1]
    angular = {}
    for key, panel in result["transfers"][name].items():
        if panel["energy"] != 54.4:
            continue
        rows = panel["rows"]
        i, = [i for i, row in enumerate(rows)
              if (row["channel"], row["angle"]) == ("s_over_p", 90)]
        low, high = panel["band"][i]
        angular[key] = {}
        for suffix in ("constant", "constant-transit-phase"):
            test = panel["scores"][family + "/" + suffix]
            value = test["prediction"][i]
            angular[key][suffix] = dict(ratio_90=value, band=[low, high],
                                        inside=low <= value <= high, six=test["williams_selected"],
                                        reference_passes=test["priority"], reference_rows=panel["priority_count"])
    summary_hash = sha(directory / "summary.json")
    receipt = dict(host=host, protocol=protocol, release=release,
                   summary_sha256=summary_hash, selected=name,
                   training_score=winner["score"], strengths=winner["strengths"],
                   trials=sum(r["trials"] for r in records), angular=angular)
    profile_path = directory / "profile-summary.json"
    if profile_path.exists():
        profile = json.loads(profile_path.read_bytes())
        tasks = {(tuple(r["job"]), r["sign"]) for r in profile["trials"]}
        if (profile["first_stage"] != summary_hash
                or tasks != set(itertools.product(expected, (-1, 1)))
                or len(tasks) != len(profile["trials"])):
            raise ValueError("Inconsistent profile or missing starts")
        allowed = [r for r in profile["trials"] if r["fit"] is not None]
        detail = dict(code=profile["code"], sha256=sha(profile_path),
                      attempts=len(tasks), feasible=len(allowed),
                      limit=profile["limit"], endpoints=profile["endpoints"])
        if protocol == "five-angles":
            # Retrospective examples at one common cap. Prefer the larger
            # training-band margin over a more extreme 90-degree prediction.
            examples = {}
            for label in ("below", "above"):
                eligible = []
                for r in allowed:
                    ratios = r["fit"]["ratio_90"]
                    bands = {m: angular[m + "-54.4"]["constant"]["band"] for m in ("34", "36")}
                    outside = all(ratios[m] < band[0] if label == "below" else ratios[m] > band[1]
                                  for m, band in bands.items())
                    if r["job"][2] == 2 and outside:
                        eligible.append(r)
                if eligible:
                    examples[label] = max(eligible, key=lambda r: r["fit"]["minimum_slack"])
            detail["two_hartree_examples"] = examples
        receipt["profile"] = detail
    return receipt


if __name__ == "__main__":
    receipt = {host: score(host) for host in ("brain-d1", "brain-d2")}
    save(ROOT / "held-results.json", receipt)
    print(json.dumps(receipt, indent=2))
