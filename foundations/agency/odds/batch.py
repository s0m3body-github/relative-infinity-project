"""Keep the full previous physical input and observer records available to each trial."""
from ..receipts.batch import plain, submit as previous, tests


def submit(name, parts, inputs, evaluate, review):
    prior = ["use-plan.md", "bridge.py", "use.py", "price-plan.md", "price.py",
             "receiptprice.json", "receiptmix.json"]
    local = ["__init__.py", "protocol.md", "batch.py", "prior.py", *inputs]
    previous(name, parts, [*prior, *("../odds/"+p for p in local)], evaluate, review)
