"""Common regressions and rule inventories. Execution success never decides a gap."""
from collections import Counter
import csv

from .catalogue import ROOT, SPECS, definitions, matrix, read, verify_pin, versioned


def historical(preparation):
    spec = read(SPECS/"register.json")
    if preparation not in spec["preparations"]:
        raise ValueError(f"Unknown preparation {preparation}")
    labels = read(ROOT/spec["source_labels"])
    with (ROOT/spec["table"]).open(newline="", encoding="utf-8") as stream:
        rows = [r for r in csv.DictReader(stream) if r["preparation"] == preparation]
    if not labels.keys() <= {r["case"] for r in rows}:
        raise ValueError("Source label refers to an unknown measurement")
    for row in rows:
        # Some reports identify a table or channel where the historical CSV gives a URL.
        row["report_source"] = labels.get(row["case"], row["source"])
    return rows


def register_index():
    """Keep archived empirical cases searchable, with only explicit mechanism links."""
    from .providers import routes

    spec = read(SPECS/"register.json")
    inventory = read(ROOT/spec["inventory"])
    physics, challenges = matrix(definitions())
    result = {}
    for prep in spec["preparations"]:
        rows = historical(prep)
        implementations = routes(prep)
        if len(rows) != spec["cases"] or len({r["case"] for r in rows}) != len(rows):
            raise ValueError(f"Invalid historical registry in {prep}")
        priorities = {r["case"] for r in rows if r["hajduch_verdict"] == "GAP"
                      and r["reference_verdict"] == "PASS"}
        if (physics.keys() != {r["case"] for r in rows} or priorities != challenges.keys()
                or not all(v.strip() for v in challenges.values())):
            raise ValueError(f"Incomplete or stale physical assumption matrix for {prep}")
        for r in rows:
            case = r["case"]
            groups = inventory["uses"].get(case, [])
            links = sorted(k for k, dep in inventory["dependencies"].items() if dep[1] in groups)
            route = implementations[case]
            entry = result.setdefault(case, {"dependencies": links or None, "source_file": route.source,
                                             "physical_assumptions": physics[case],
                                             "challenge": challenges.get(case),
                                             "function": route.function, "preparations": {}})
            entry["preparations"][prep] = {k: r[k] for k in (
                "observation_and_calibration", "units", "records", "criterion", "source", "report_source",
                "reference", "reference_family", "hajduch_verdict", "reference_verdict")}
    if len(result) != spec["cases"]:
        raise ValueError("Different historical case sets")
    return result


def check_register(preparation, readings):
    """Compare every case by ID. An equal number of passes is insufficient."""
    spec = read(SPECS/"register.json")
    rows = historical(preparation)
    expected = {r["case"]: (r["hajduch_verdict"], r["reference_verdict"], int(r["records"]),
                            r["criterion"], r["report_source"]) for r in rows}
    keys = ("candidate", "reference", "counts", "criterion", "source")
    actual = {r["case"]: tuple(r[k] for k in keys) for r in readings}
    if not len(actual) == len(readings) == len(rows) == len(expected) == spec["cases"]:
        raise ValueError(f"Missing or duplicate cases for {preparation}")
    if actual.keys() != expected.keys():
        raise ValueError(f"Unknown or missing IDs {actual.keys() ^ expected.keys()}")
    changed = {k: [field for field, a, b in zip(keys, actual[k], expected[k], strict=True) if a != b]
               for k in expected if expected[k] != actual[k]}
    if changed:
        raise ValueError(f"Changed protocol or outcome for {preparation} {changed}")
    observations = sum(r[2] for r in actual.values())
    if observations != spec["observations"]:
        raise ValueError(f"Changed observation count for {preparation}")
    return dict(cases=len(actual), observations=observations,
                scores=dict(Counter(f"{a}/{b}" for a, b, *_ in actual.values())))


def compare_reports(preparation, digest, by_case):
    """Compare against immutable observations, including the signed numerical reports."""
    spec = read(SPECS/"register.json")
    def pinned(field):
        return read(verify_pin(ROOT, spec[field], spec[field + "_sha256"]))

    reference, = (r["audit"]["report_sha256"] for r in pinned("reports")
                  if r["job"]["recipe"] == "measurement-replay"
                  and r["audit"]["preparation"] == preparation)
    variants = {v["reports"]: v["digests"] for v in pinned("case_reports").values()
                if v["preparation"] == preparation}
    expected = variants[reference]
    if len(by_case) != spec["cases"] or by_case.keys() != expected.keys():
        raise ValueError(f"Incomplete measurement digest set for {preparation}")
    changed = sorted(k for k in expected if by_case[k] != expected[k])
    if variants.get(digest) != by_case:
        raise ValueError(f"Unrecognized full or case reports for {preparation} {changed}")
    # A previously observed numerical difference is still a strict regression gap.
    return dict(report_sha256=digest, previous_sha256=reference, same_report=digest == reference,
                matched_case_digests=len(expected)-len(changed), changed_cases=changed)


def replay_register(preparation, case=None):
    """Read one signed report or check the whole ordered measurement register."""
    from hashlib import sha256
    import json
    from simulator.job_budget import enter
    from .providers import routes

    enter()
    providers = routes(preparation)
    if case is not None:
        if case not in providers:
            raise ValueError(f"Unknown registered case {case}")
        return dict(evidence_mode="fresh_provider_replay", preparation=preparation,
                    **providers[case].evaluate())
    reports = [provider.evaluate() for provider in providers.values()]
    summary = check_register(preparation, [
        dict(case=r["case"], reference=r["standard"]["status"], candidate=r["status"],
             counts=len(r["comparison"]["points"]), criterion=r["criterion"], source=r["source"])
        for r in reports
    ])
    # Match the historical serializer, including normalization of integer dictionary keys.
    def digest(value):
        canonical = json.dumps(value, sort_keys=True, allow_nan=False, separators=(",", ":"))
        return sha256(canonical.encode()).hexdigest()

    normalized = json.loads(json.dumps(reports, allow_nan=False))
    return dict(preparation=preparation, evidence_mode="fresh_provider_replay",
                **summary, report_sha256=digest(normalized),
                by_case={r["case"]: digest(r) for r in normalized})


def compare(catalogue, study, rows, before, after):
    """Show tradeoffs within one frozen experiment, without awarding scientific credit."""
    spec = study.spec
    def terms(model):
        return set(map(versioned, spec["assumptions"] + spec["models"][model]))

    old, new = terms(before), terms(after)
    changes = {r["setting"]: (r["models"][before]["verdict"], r["models"][after]["verdict"])
               for r in rows}
    if not changes or len(changes) != len(rows):
        raise ValueError("Cannot compare unmatched or empty coverage")
    counts = {m: dict(Counter(catalogue.assumptions[t][0] for t in terms(m))) for m in (before, after)}
    unknown = [k for k, v in spec["resources"].items() if v is None]
    removed, added = old-new, new-old
    lost = [k for k, pair in changes.items() if pair == ("PASS", "GAP")]
    blockers = []
    if lost:
        blockers.append("Lost a previously passing setting")
    if len(new) >= len(old):
        blockers.append("No decrease in declared assumption count")
    if unknown:
        blockers.append("Unpriced physical resources")
    if any(catalogue.assumptions[x][0] in ("fit", "exception") for x in added):
        blockers.append("Added a fitted input or special case")
    return dict(before=before, after=after, counts=counts, removed=sorted(removed), added=sorted(added),
                gained=[k for k, pair in changes.items() if pair == ("GAP", "PASS")],
                lost=lost, blockers=blockers, eligible_for_review=not blockers,
                compared_settings=len(changes), resources=spec["resources"], unpriced=sorted(unknown),
                fewer_assumptions=len(new) < len(old))
