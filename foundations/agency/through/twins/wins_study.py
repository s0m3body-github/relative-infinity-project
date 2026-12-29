"""Preserve original trials. Add retrospective ceiling tests, no pooling."""
from itertools import product
from pathlib import Path
import json
from .batch import submit,tests
from .wins import limits,region,PENALTY
from ....local_dynamics.entanglement import bell
from ..reproduce import equal

PARTS = [f"{c}_{t}_{h}" for c,t,h in product((1,2),(-700,0,700),(3400,3700,4000))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.twins.test_wins",
                     "foundations.local_dynamics.entanglement.test_records.Delft",
                     "foundations.agency.uncertainty.test_delft")
    data = bell.run(*k.split("_"))
    n,w = data["n"],data["wins"]
    return dict(flags=[],data=data,point=region(data["S"]),single=limits(n,w,20),
                both=limits(n,w,40))


def review(rows):
    out = bell.reduce({tuple(k.split("_")):rows[k]["data"] for k in PARTS})
    file = Path(bell.__file__).with_name("delft-evidence.json")
    original = json.loads(file.read_text())["files"]["summary.json"]["data"]
    original.pop("inputs")
    flags = []
    if not equal(original,json.loads(json.dumps(out))):
        flags.append("original")
    if abs(bell.LOCAL-.75-float(PENALTY))>1e-14:
        flags.append("settings")
    main = [{j:rows[k][j] for j in ("point","single","both")} for k in ("1_0_3700","2_0_3700")]
    return dict(flags=flags,tests=rows["tests"]["tests"],cases=main,
                controls=out["sensitivities"],transfer=out["transfer"])


if __name__=="__main__":
    ent = "../../../local_dynamics/entanglement/"
    submit("twinwins",PARTS,["wins.py","test_wins.py","../reproduce.py",
           "../../uncertainty/test_delft.py","../../uncertainty/delft.py",
           *[ent+k for k in ("batch.py","bell.py","test_records.py","delft-evidence.json",
                             "data/delft1.csv","data/delft2_new.csv","data/delft2_old.csv")]],evaluate,review)
