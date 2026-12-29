"""Use the pinned custody comparison and its pair of exposed sign physics controls."""
from ..preservation.batch import plain, submit as previous, tests


def submit(name, parts, inputs, evaluate, review):
    prior = ["keepsign.json", "reserves.py", "ties.py", "custody.py", "switch.py",
             "custody_study.py", "keepswitch.json", "../lifetime/planner.py"]
    current = ["__init__.py", "protocol.md", "batch.py", "contacts.py", *inputs]
    previous(name, parts, [*prior, *("../receipts/"+p for p in current)], evaluate, review)
