"""Direct reproduction of the colleague's t=200 compact-packet preparation."""
import sys
from rip_queue.science import evidence,verdict
from . import outgoing as o

GRID = dict(o.BENCH,resolution=["24","48"])


if __name__=="__main__":
    evidence("reading",o.run(*sys.argv[1:],stop=200))
    verdict("diagnostic")
