"""Verify the two generations of photometry packets before the final reduction."""

from itertools import product
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import survey as a

OLD = {**a.SOURCE, "inputs": {
    **a.SOURCE["inputs"],
    "survey.py":"bce2082e6b9906e78e11979bb759b73be24a7ae0efdfe5e64efa2dc267afb588",
    "test_survey.py":"54ceca74071a1dbc0fc3f7234f604de8c51373c510c85599ef8fbb8b08cc822b",
}}


def original(par):
    return par["shape"] == "roche" or (par["setting"], par["radius"]) == ("inclusive",7)


def main():
    packets,ids = parents("j0651-inertia-fit-trial",revision_group=original)
    rows, counts = {}, [0,0]
    for par,files in packets:
        first = original(par)
        record = files["reading.json"]
        key = tuple(par[k] for k in a.GRID)
        if (key in rows or par != record["parameters"]
                or record["sources"] != (OLD if first else a.SOURCE)):
            raise ValueError(("input mismatch",key))
        if not first and (record["row"]["free"]["optical"] or
                          sum(record["row"]["free"]["state"][:2]) < 1):
            raise ArithmeticError("expected only the unconstrained high-mass controls")
        rows[key] = record
        counts[0 if first else 1] += 1
    if counts != [110,90] or set(rows) != set(product(*a.GRID.values())):
        raise ValueError("incomplete parameter grid")
    result = a.summary((rows,ids))
    result.update(retained=counts[0], recovered=counts[1], original_sources=OLD["inputs"])
    return result


if __name__ == "__main__":
    evidence("summary",main())
    verdict("diagnostic")
