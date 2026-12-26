"""Independent field targets and original controls. No receiver output enters a propagation."""
from pathlib import Path
import json
from .. import field
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from synthesis.consolidation.returns.pattern.compact.balls import wave

HERE = Path(__file__).parent
BASE = HERE.parent
OLD = list(range(104,121,4))
NEW = [k for k in range(104,121) if k not in OLD]
PARTS = ["tests","old","proofs","wave-120"]+[
    f"{m}-{k}" for k in NEW+OLD for m in (120,90,60,30) if k in NEW or m==120]
FILES = [HERE/"protocol.md", HERE/"test_targets.py", BASE/"field.py", BASE/"propagation.json",
         *(BASE/p for p in ("five.py","five.json","five-proof.json","measurements.json","transfer.json",
                         "counting.py","certificate.py","recheck.py","transfer.py","test_flight.py",
                         "test_five.py","test_transfer.py","test_source.py","test_recheck.py")),
         *sorted((BASE/"input").glob("hp*")),
         *(Path(wave.__file__).parent/p for p in ("wave.py","test_wave.py","test_balls.py","spectral.py","field.json")),
         "rip_queue/recipes/pointer-field-run.json","rip_queue/recipes/pointer-field-score.json",
         "rip_queue/studies/pointer-field.json"]


def previous(m,k):
    if k not in OLD:
        raise ValueError("Unseen phase")
    with (BASE/"propagation.json").open() as f:
        return json.load(f)["trials"][f"fourth-{m}-{k//4}"]["snapshots"][-1]["right"]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_targets")
    if part=="old":
        return tests(*[field.__package__+".test_"+k for k in
                       ("flight","five","source","transfer","recheck")],
                     wave.__package__+".test_wave",wave.__package__+".test_balls")
    if part=="proofs":
        from .. import five,recheck
        return dict(three=recheck.verify(),five=five.verify(),flags=[])
    if part=="wave-120":
        return field.trial("fourth",120,0,40)
    m,k = map(int,part.split("-"))
    return field.trial("fourth",m,k/4,600)


def review(rows):
    if set(rows)!=set(PARTS):
        raise ValueError("Coverage")
    flags,changes = [],{}
    for k in NEW+OLD:
        def data(m):
            if k in OLD and m!=120:
                return previous(m,k)
            row = rows[f"{m}-{k}"]
            if row["m"]!=m or row["phase32"]*4!=k or row["snapshots"][-1]["time"]!=600:
                raise ValueError("Mismatched target")
            return row["snapshots"][-1]["right"]
        ms = [30,60,90,120] if k in NEW else [60,90,120]
        diff = [[a-b for a,b in zip(data(m),data(q),strict=True)] for m,q in zip(ms,ms[1:])]
        changes[str(k)] = diff
        if max(map(abs,diff[-1]))>=.00006:
            flags.append(str(k))
    err = rows["wave-120"]["relative"]
    if err>=4.97e-8:
        flags.append("wave")
    return dict(flags=flags,changes=changes,exact=err,
                drift=max(r.get("drift",0.) for r in rows.values()),
                symmetry=max(r.get("symmetry",0.) for r in rows.values()),
                tests=rows["tests"]["tests"]+rows["old"]["tests"])


if __name__=="__main__":
    run("pointer-field",PARTS,FILES,evaluate,review)
