"""Portable evidence for finite trips, with the original preparation and decoder."""
from ..retention.batch import plain, submit as prior, tests


def submit(name,parts,files,evaluate,review):
    paths = ["__init__.py","protocol.md","line.py","world.py","batch.py",*files]
    prior(name,parts,["flight.py",*("../retrieval/"+s for s in paths)],evaluate,review)
