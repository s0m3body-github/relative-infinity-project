"""Check the self-contained field archive before publication."""
from pathlib import Path
import sys
from rip_queue.science import evidence, verdict

base = Path("repo/publication/drafts/hidden-phase-review")
sys.path.insert(0,str(base.resolve()))
import returns

results = returns.replay()
evidence("codes",dict(counts=results["panel"].pop("counts")))
for law in ("linear","thirring"):
    evidence(law,dict(labels=results["launch"]["frozen"][law].pop("labels")))
evidence("summary",results)
verdict("diagnostic")
