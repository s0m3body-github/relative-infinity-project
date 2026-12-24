"""Join the two prespecified grids without distributing different laws across observations."""
import json
from pathlib import Path

from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence,verdict
from .laws import NAMES,pieces

PARENTS = {
    "support-review":("d03dc00317a56d454d52d8c38b44af2547b6ddb0","comparison.json"),
    "support-link-review":("88978be01ba089bd5909e8ee7ef8edca39f99623","links.json")
}


def combine(gravity,links):
    grid = links["grid"]
    if set(gravity["laws"])!=set(NAMES) or len(grid)!=192:
        raise ValueError("unmatched studies")
    result = {}
    for law in NAMES:
        body = gravity["laws"][law]
        trials = {key:v for key,v in grid.items() if key.split("/")[0]==law}
        if len(trials)!=(20 if pieces(law)[1] else 2):
            raise ValueError("incomplete signal controls")
        gates = {}
        for key,row in trials.items():
            delay = row["delay_at_ray"]
            if key in links["flags"]:
                label = "check numerical sensitivity"
            elif not row["possible"]:
                label = "private probability above one"
            elif abs(delay)>2e-10:
                label = "forward speed inconsistent with relaxed ruler"
            elif not all(p["within_two"] for p in row["eclipses"]):
                label = "misses a solar reading"
            else:
                label = "compatible at checked precision"
            gates[key] = dict(diagnosis=label,forward_minus_return=delay,
                              covariance_allows=row["covariance_allows"],
                              first_order_index=row["slope"])
        timing = {}
        for gas,sol in body["stars"].items():
            timing[gas] = dict(unresolved=sol["unresolved"],eligible=sol["used"],
                               signed_range_ppm=sol["signed_span_ppm"])
            for cap,sets in sol["compatible_or_unresolved_dwarf"].items():
                # Keep the SAME sampled central enthalpy in all reductions.
                timing[gas][cap] = sorted(set.intersection(*(set(xs) for xs in sets)))
        result[law] = dict(signal=gates,not_excluded_or_dwarf_ambiguous=timing,
                           nominal_images={k:v["within68"] for k,v in body["priors"].items()},
                           image_delta=body["shadow"],stellar_tails={k:v["tail"] for k,v in body["s2"].items()},
                           mercury_signed_beta=body["mercury_signed_beta"])
    return result


def main():
    packets,hashes = {},{}
    for path in Path("/parents").glob("*.json"):
        item = json.loads(path.read_bytes())
        run = item["run"]
        key = run["recipe"]
        rev,filename = PARENTS[key]
        if (key in packets or run["revision"]!=rev or run["status"]!="completed" or
            run["id"]!=path.stem or not verified_steps(run,item["receipts"])):
            raise ValueError("unexpected study revision or receipt")
        hashes[path.stem] = sha(path)
        packets[key] = item["files"][filename]["data"]
    joined = combine(packets["support-review"],packets["support-link-review"])
    evidence("shared-law",dict(inputs=hashes,grid=joined,flags=packets["support-link-review"]["flags"],
             note="Conditional compatibility only. An unresolved interval is not a measured match."))
    verdict("diagnostic")


if __name__=="__main__":
    main()
