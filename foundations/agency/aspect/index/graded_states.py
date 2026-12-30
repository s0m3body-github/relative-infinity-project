"""Compare the loop index and evoked complexity across the graded states that were run."""
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import graded as g


def states():
    data,ids = collect(g.STATE,g.grid(g.STATE),lambda z:z["sources"]==g.SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    out = {}
    for gain in sorted({p.split(":")[2] for p in rows}):
        unit = rows[f"state:awake:{gain}"]
        out[gain] = {}
        for p,z in rows.items():
            _,s,x = p.split(":")
            if x==gain:
                out[gain][s] = dict(index=z["duration"]/unit["duration"],won=z["won"],
                                    index_when_won=z["duration_when_won"]/unit["duration_when_won"] if unit["duration_when_won"] else None,
                                    evoked_complexity=z["evoked_complexity"],
                                    evoked_complexity_over_awake=z["evoked_complexity"]/unit["evoked_complexity"] if unit["evoked_complexity"] else None,
                                    evoked_complexity_normalised=z["evoked_complexity_normalised"],
                                    evoked_late_extent=z["evoked_late_extent"])
    return dict(sources=g.SOURCES,inputs=ids,by_core_gain=out,raw=rows,
                published_complexity_maximum=dict(awake=.53,dream=.48,ketamine=.43,deep=.25,cutoff=.31),
                author_anchors=dict(awake=1,dream=(.1,.6)),
                scope="Toy core with a slow store and a delayed world path. lucid also stands for a paralysed person with memory. "
                      "awake_slow_world doubles a pure transport delay and is an adverse control for duration weighting. "
                      "The evoked complexity is a phrase count of the difference pattern after a pulse, not the clinical index.")


if __name__=="__main__":
    evidence("summary",states())
    verdict("diagnostic")
