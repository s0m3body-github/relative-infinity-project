"""Scheduled graph sample."""
import sys
from rip_queue.science import evidence,verdict
from .mesh import run
if __name__=="__main__":
    evidence("sample",run(*sys.argv[1:]))
    verdict("diagnostic")
