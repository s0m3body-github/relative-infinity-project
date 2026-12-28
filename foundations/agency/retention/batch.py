"""Study jobs use the same return, scoring and archive routines as the previous scan."""
from ..continuity.batch import plain, tests, submit as previous

CORE = ["../lifetime/cell.py", "../lifetime/mark.py", "../lifetime/forward.py",
        "../continuity/inherit.py", "../continuity/frontier.py"]


def submit(name, parts, inputs, evaluate, review):
    local = ["__init__.py", "protocol.md", "batch.py", "loan.py", *inputs]
    files = CORE + ["../retention/"+path for path in local]
    previous(name, parts, files, evaluate, review)
