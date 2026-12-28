"""Inputs for exact repeated decisions, including the previous physical kernels."""
from ..retrieval.batch import plain, submit as prior, tests


def submit(name,parts,files,evaluate,review):
    paths = ["__init__.py","protocol.md","channel.py","batch.py",*files]
    prior(name,parts,["flag.py",*("../reliance/"+s for s in paths)],evaluate,review)
