"""Round trip through production blocks, the image fit, and the scoring rules."""
from rip_queue.science import evidence, verdict
from . import study as s


if __name__=="__main__":
    s.checks()
    y=s.sector("2.5","main","wave","0.5","0")
    evidence("check",dict(info=y["info"],interval=y["interval"],phase=y["phase"],solve=y["solve_s"]))
    verdict("diagnostic")
