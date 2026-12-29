"""Digest the earlier controls alongside each new physical comparison."""
from ..odds.batch import plain, submit as previous, tests


def submit(name, parts, inputs, evaluate, review):
    base = ["finance.py", "oddsprior.json", "oddsbody.json", "oddsbit.json"]
    local = ["__init__.py", "protocol.md", "batch.py", "station.py", *inputs]
    previous(name, parts, [*base, *("../probes/"+s for s in local)], evaluate, review)
