"""Use integer certificates in place of random trials at growing reference counts."""
from .batch import submit, tests
from .scale import compare
import json
from pathlib import Path
from .passage import certify

SIZES = (2,4,8,16,32,64,128,256)
PARTS = [str(j)+str(k) for j in (2,4,6,7) for k in SIZES]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.actuator.test_scale","foundations.agency.actuator.test_meter")
    j,size = int(k[0]),int(k[1:])
    trial = dict(flags=[],**compare(j,size))
    old = Path(__file__).with_name("issued")/"scale-result.json"
    if trial!=json.loads(old.read_text())["results"][k]:
        raise ArithmeticError("changed moment certificate")
    return dict(**trial,passage=certify(j,size,trial))


def review(rows):
    return dict(flags=[],tests=rows["tests"]["tests"],
                strict=sum(rows[k]["saving"]>0 for k in PARTS),
                improved=sum(rows[k]["passage"]["saving"]>0 for k in PARTS),
                passage={j:[[i,rows[j+str(i)]["fixed"],rows[j+str(i)]["passage"]["slots"]]
                           for i in SIZES] for j in "2467"},
                report={j:[[i,rows[j+str(i)]["fixed"],rows[j+str(i)]["sufficient"]]
                           for i in SIZES] for j in "2467"})


if __name__=="__main__":
    submit("motorscale",PARTS,["meter.py","chain-plan.md","scale.py","test_scale.py",
           "test_meter.py","passage.py","issued/scale-result.json",
           "issued/test_scale.py.txt","issued/scale_study.py.txt"],evaluate,review)
