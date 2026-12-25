"""Check the evidence package, including the threshold follow-up, from its root."""
import json
from pathlib import Path
import sys
from rip_queue.data import sha
from . import replay, threshold, figure
from .batch import HERE


def verify():
    audit = replay.audit()
    old = replay.read("replay")
    if old["flags"] or len(old["audit"]["matches"]) != 18:
        raise ValueError("portable row replay incomplete")
    replay.compare(audit,old["results"]["audit"])
    if (HERE/"clock.svg").read_text()!=figure.draw():
        raise ValueError("figure changed")
    result = replay.read("threshold")
    for record in (result,old):
        for file,expected in record["sources"].items():
            if sha(file)!=expected:
                raise ValueError(file)
    if result["flags"] or set(result["results"])!=set(threshold.TRIALS):
        raise ValueError("check threshold trials")
    replay.compare(threshold.review(result["results"]),result["audit"])
    differences = {}
    for g in (24,48):
        for n in (8*g,16*g):
            clock = result["results"][f"counter-{g}-{n}"]["result"]
            flux = result["results"][f"flux-{g}-{n}"]["result"]
            ticks = clock["events"]["primary"]["ticks"]
            if len(ticks)!=8 or (clock["peak"]>=.00003)!=(g==24):
                raise ValueError("wrong threshold direction")
            # Sum the measured losses and radiation from the individual windows.
            # Test the integrated body balance directly in lab coordinates.
            maximum = 0.
            for side in ("left","right"):
                stored = 0.
                for x in flux[side]:
                    stored += x["lab"]-x["return"]-x["loss"]
                    maximum = max(maximum,abs(stored-x["stored_lab"])/flux["k"])
            if maximum>=1.e-5:
                raise ValueError("cumulative lab energy")
            differences[f"{g}-{n}"] = maximum
    inventory = json.loads((HERE/"inventory.json").read_bytes())
    for group in inventory["uses"].values():
        if not set(group)<=inventory["dependencies"].keys():
            raise ValueError("missing assumption")
    paths = [*HERE.glob("mirror-*.json"),HERE/"regression.json",HERE/"initial.json",
             HERE/"clock.svg",HERE/"inventory.json",Path(__file__)]
    return dict(checked={str(p.relative_to(Path.cwd())):sha(p) for p in sorted(paths)},
                lab_energy_error=differences,changed_sources=audit["updated_since_first_return"],
                retained_failures=replay.read("flux")["audit"]["failed_predictions"],flags=[])


if __name__=="__main__":
    data = verify()
    if sys.argv[1:]==["--queue"]:
        from rip_queue.science import evidence, verdict
        evidence("summary",data)
        verdict("diagnostic")
    else:
        print(json.dumps(data,indent=2))
