"""Explain a strict comparison failure using exact archived variants. Never waive it."""
from simulator.lab.catalogue import ROOT, SPECS, read, verify_pin
from .parallel_reductions import parents
from .science import evidence, verdict

OBSERVER = "synthesis/consolidation/world/relational/observer/"
ARCHIVES = {
    OBSERVER+"isolation-legacy-inputs.json": "852aaccffca0df9bc6595462d9eb4c5f79b9b4552b19ff7cb24accf68d650b76",
    OBSERVER+"observer-isolation-audit.json": "b4f65fde37ccab328e838f2297b28b38b3aa26e57c4f83bf7b6056fc10fc98db",
}


def main():
    packets, inputs = parents(("measurement-replay", "architecture-check", "architecture-pair"))
    if len(packets) == 2 and all("measurements.json" in files and "check.json" in files
                                 for _, files in packets):
        packets = [(p, files) for params, files in packets
                   for p in (params, {"part": "routes-" + params["preparation"]})]
    legacy, audit = [read(verify_pin(ROOT, path, digest)) for path, digest in ARCHIVES.items()]
    contract = read(SPECS/"register.json")
    reports = read(verify_pin(ROOT, contract["reports"], contract["reports_sha256"]))
    reference = {r["audit"]["preparation"]: r["audit"]["report_sha256"]
                 for r in reports if r["job"]["recipe"] == "measurement-replay"}
    result = {}
    for params, files in packets:
        if "part" in params:
            run = files["check.json"]
            hashes, method = run["by_case"], "named"
        else:
            run = files["measurements.json"]
            hashes, method = {r["case"]: r["report_sha256"] for r in run["readings"]}, "original"
        prep, digest = run["preparation"], run["report_sha256"]
        variants = {x["reports"]: x for x in legacy.values() if x["preparation"] == prep}
        if (len(hashes) != contract["cases"] or digest not in variants
                or hashes != variants[digest]["digests"]):
            raise ValueError(f"Unrecognized report for {prep} via {method}")
        prior = variants[reference[prep]]["digests"]
        if prior.keys() != hashes.keys():
            raise ValueError("Missing or unexpected case")
        changed = sorted(k for k in hashes if hashes[k] != prior[k])
        shifts = audit["results"]["files"]["historical_differences"][prep]
        if changed and changed != sorted(shifts):
            raise ValueError("Unexplained changed case")
        result.setdefault(prep, {})[method] = dict(
            current=digest, previous=reference[prep], matched=len(hashes)-len(changed),
            historical_shift_in_errors={k: shifts[k]["reading_shift_in_errors"] for k in changed})
    if (len(packets) != 4 or set(result) != set(contract["preparations"])
            or any(set(pair) != {"named", "original"} for pair in result.values())):
        raise ValueError("Require one original and one named report per preparation")
    evidence("history", dict(sources=ARCHIVES, inputs=inputs, comparisons=result))
    verdict("gap" if any(r["current"] != r["previous"] for pair in result.values()
                         for r in pair.values()) else "diagnostic")


if __name__ == "__main__":
    main()
