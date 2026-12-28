"""Share the previous trial and physical inputs with the new study."""
from ..reliance.batch import plain, submit as previous, tests


def submit(name,parts,files,evaluate,review):
    paths = ["__init__.py","protocol.md","policy.py","forward.py","batch.py",*files]
    previous(name,parts,["edge.py",*("../calibration/"+s for s in paths)],evaluate,review)
