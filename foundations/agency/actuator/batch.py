"""Keep the original contact, cost, clock and eligibility evidence pinned."""
from ..probes.batch import plain, submit as previous, tests


def submit(name, parts, inputs, evaluate, review):
    base = ["questions.py","price.py","router.py","route-plan.md","probeprice.json",
            "proberouter.json","freeze-plan.md","freeze.py","latch.py","probebit.json"]
    local = ["__init__.py","protocol.md","batch.py","line.py",*inputs]
    previous(name,parts,[*base,*("../actuator/"+p for p in local)],evaluate,review)
