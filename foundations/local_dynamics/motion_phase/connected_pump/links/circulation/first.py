"""First six-cycle detector forecast on the complete four-step forward grid."""
from rip_queue.science import evidence,verdict
from . import grid,returns

if __name__=="__main__":
    returns.checks()
    record=grid.collect("drift-image",("forward",),("four",),
                        returns.PLANS["image"][1],returns.WIDTH,analyze=returns.summarize)
    evidence("first",record)
    verdict("diagnostic")
