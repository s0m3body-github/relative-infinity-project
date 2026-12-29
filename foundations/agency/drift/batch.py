"""Pin the same earlier actuator, contact and mortality controls on the new trials."""
from ..actuator.batch import plain, submit as previous, tests


def submit(name, parts, inputs, evaluate, review):
    base = ["meter.py","budget.py","chain-plan.md","motorpick.json","motorcost.json"]
    local = ["__init__.py","protocol.md","batch.py","channel.py",*inputs]
    previous(name,parts,[*base,*("../drift/"+p for p in local)],evaluate,review)
