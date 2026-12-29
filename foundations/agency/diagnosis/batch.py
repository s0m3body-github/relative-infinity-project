"""Use the earlier contact, hidden producer and physical replay unchanged."""
from ..calibration.batch import plain, submit as previous, tests


def submit(name, parts, files, evaluate, review):
    local = ["__init__.py", "protocol.md", "batch.py", *files]
    core = ["signmix.json", "lag-plan.md", "reset-plan.md", "reset.py", "lag.py"]
    previous(name, parts, [*core, *("../diagnosis/"+s for s in local)], evaluate, review)
