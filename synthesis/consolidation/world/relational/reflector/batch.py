"""Record the inputs to each trial and require all of them before review."""
from pathlib import Path
import sys
import unittest

from rip_queue.data import sha
from rip_queue.science import evidence, verdict

HERE = Path(__file__).parent


def tests(*names):
    suite = unittest.defaultTestLoader.loadTestsFromNames(names)
    result = unittest.TextTestRunner().run(suite)
    return dict(tests=result.testsRun,
                flags=[(t.id(), msg) for t, msg in result.failures+result.errors+result.skipped])


def run(name, parts, files, evaluate, review):
    paths = [Path(__file__), Path(sys.modules["__main__"].__file__), *map(Path, files)]
    sources = {p.resolve().relative_to(Path.cwd()).as_posix(): sha(p) for p in paths}
    if len(sys.argv) > 1:
        part, = sys.argv[1:]
        if part not in parts:
            raise ValueError(part)
        row = evaluate(part)
        evidence("reading", dict(parameters=dict(part=part), sources=sources, row=row))
    else:
        from rip_queue.parallel_reductions import parents
        packets, inputs = parents(name+"-run")
        rows = {}
        for parameters, data in packets:
            z = data["reading.json"]
            if parameters != z["parameters"] or z["sources"] != sources:
                raise ValueError("mismatched sources")
            rows[parameters["part"]] = z["row"]
        if set(parts) != rows.keys():
            raise ValueError("missing trials")
        flags = {p: z["flags"] for p, z in rows.items() if z["flags"]}
        audit = review(rows)
        if audit.get("flags"):
            flags["review"] = audit["flags"]
        row = dict(sources=sources, inputs=inputs, results=rows, audit=audit, flags=flags)
        evidence("summary", row)
    verdict("gap" if row["flags"] else "diagnostic")
