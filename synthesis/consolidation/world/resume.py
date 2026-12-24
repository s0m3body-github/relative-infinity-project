"""Use the 29 verified parents unchanged and complete the two missing controls."""
from rip_queue.science import evidence, verdict
from . import readings as r

PRIOR = "a3bd07cdd3487ae491d2f19a6251597d445f07558f51ebc18adb4e8754ad8877"


def resume():
    missing = [p+".distant" for p in r.PREPS]
    grid = dict(part=[k for k in r.GRID["part"] if k not in missing])
    inputs = {**r.SOURCES,"synthesis/consolidation/world/readings.py":PRIOR}
    data,ids = r.collect("world-readings-run",grid,lambda v:v["sources"]==inputs)
    for k in missing:
        data[k,] = dict(row=r.run(k))
    return dict(**r.reduce_rows(data,ids),replayed=missing,prior_sources=inputs)


if __name__=="__main__":
    results = resume()
    evidence("summary",results)
    verdict("gap" if results["regressions"] else "diagnostic")
