"""Close the open tails, retaining the earlier unresolved comparisons."""
from pathlib import Path
import json
from .batch import plain,submit,tests
from .extension import continuation
from .reserve import dispatch
from .channel import tv

PARTS = [str(i) for i in range(18,40)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.uncalibrated.test_extension")
    result = continuation(int(k))
    observed = format(float(result.pop("check")[96]),".11g")
    early = json.loads(Path(__file__).with_name("lawuniform.json").read_text())
    if early["results"]["P"+k]["data"]["88"]["net96"]!=observed:
        raise ArithmeticError("archive")
    return plain(dict(flags=[],**result))


def review(rows):
    early = json.loads(Path(__file__).with_name("lawuniform.json").read_text())["audit"]
    if list(map(int,PARTS))!=early["perFourMillion"]["unresolved"]:
        raise ArithmeticError("selection")
    stalled = []
    for _,d,e,m in early["outside"]:
        z = (int(e),int(m))
        if tv(int(d)) and any(dispatch(z,int(d),False)):
            stalled.append([d,e,m])
    return dict(flags=[],tests=rows["tests"]["tests"],unproved=stalled,
                remaining=[i for i in PARTS if not rows[i]["after"] or rows[i]["nonnegative"]],
                latest=max((rows[i]["after"] or 0) for i in PARTS),weak=len(early["outside"]))


if __name__=="__main__":
    submit("lawextend",PARTS,["extension.py","test_extension.py","uniform.py","tail.py",
                              "trace.py","body.py","reserve.py","reserve-plan.md","price-plan.md",
                              "lawuniform.json"],evaluate,review)
