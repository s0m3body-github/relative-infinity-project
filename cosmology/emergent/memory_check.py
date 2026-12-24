"""Recheck original memory data and retain the unscaled amplitude error."""
from rip_queue.parallel_reductions import parents
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import scheduled, pair_memory as p
import unittest, json


if __name__=="__main__":
    packets,ids = parents("recurring-cosmos-pair-memory-score")
    if set(ids)!={"9682f57358aa45b28970b5489d58b13b"}:
        raise ValueError("unexpected memory study")
    report = packets[0][1]["summary.json"]
    manifest = scheduled.ROOT/"rip_queue"/"recipes"/"recurring-cosmos-pair-memory-run.json"
    grid = set(json.loads(manifest.read_bytes())["parameters"]["part"]["choices"])
    if (report["sources"]["pair_memory.py"]!=sha(scheduled.AREA/"pair_memory.py")
            or set(report["rows"])!=grid or report["sources"]["study_recipe"]!=sha(manifest)):
        raise ValueError("changed pulse grid or code")
    flags = [x for x in report["flags"] if x!="tests"]
    series = p.reduce(report["rows"],flags)["series"]
    if series!=report["series"]:
        flags.append("original comparisons differ")
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_pair_memory"))
    if not tests.wasSuccessful():
        flags.append("tests")
    controls = {}
    for key,table in series.items():
        control = controls[key] = {}
        for duration,row in table.items():
            r = row["mean"]
            if "full" not in r:
                continue
            reference = report["rows"][f"{key.split('_')[0]}_{duration}_mid"][key.split('_')[1]]["mean"]
            full,half = r["full"],r["half"]
            control[duration] = dict(full=full,half=half,ratio=full/half if half else None,
                scaled=4*half,quadratic=(16*half-full)/3,residual=(16*half-full)/3-reference)
    evidence("summary",dict(inputs=ids,original_flags=report["flags"],flags=flags,controls=controls,
        tests=tests.testsRun,trials=len(grid),checksums={k:sha(scheduled.AREA/k) for k in (
            "pair_memory.py","memory_check.py","test_pair_memory.py")}))
    verdict("gap" if flags else "diagnostic")
