"""Include the original eligibility, raw contact and preset controls in each run."""
from ..diagnosis.batch import plain, submit as previous, tests


def submit(name, parts, inputs, evaluate, review):
    prior = ["access-plan.md", "rates-plan.md", "parity-plan.md", "route.py", "copy.py",
             "rates.py", "faultrates.json", "continuation.py"]
    current = ["__init__.py", "protocol.md", "batch.py", "line.py", *inputs]
    previous(name, parts, [*prior, *("../preservation/"+p for p in current)], evaluate, review)
