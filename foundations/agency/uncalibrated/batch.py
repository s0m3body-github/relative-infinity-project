"""Pin the earlier contact, reserve and switch calculations alongside each trial."""
from ..drift.batch import plain, submit as previous, tests


def submit(name, parts, inputs, evaluate, review):
    base = ["latch.py","latch-plan.md","driftlatch.json","driftmenu.json","test_latch.py"]
    local = ["__init__.py","protocol.md","batch.py","channel.py",*inputs]
    previous(name,parts,[*base,*("../uncalibrated/"+p for p in local)],evaluate,review)
