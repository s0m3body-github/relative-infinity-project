"""Noncommuting contacts, complete word tests and a causal comparison."""
from .batch import submit,tests
from .serial import challenge

SIZES = [*range(1,64,2),95,127,255,511,1023,2047,4095]
PARTS = list(map(str,range(len(SIZES))))


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.imprint.test_serial")
    return challenge(SIZES[int(k)])


def review(rows):
    a = [rows[k] for k in PARTS]
    return dict(flags=[],tests=rows["tests"]["tests"],cases=len(a),error=max(x["error"] for x in a),
                histories=sum(x["walk"]["words"] for x in a if "walk" in x),
                comparisons=[[x["n"],x["ideal"],x["outer"],*x["noise"][2][1:]]
                             for x in a if x["n"] in (1,3,5,7,9,15,31,63,127,255,1023,4095)],
                first=a[1],timing=a[3]["orders"])


if __name__=="__main__":
    submit("serial",PARTS,["sequence.md","serial.py","test_serial.py","slot.py",
           "../keeper/audit.py","../keeper/wire.py","../keeper/bit.py","../twins/route.py",
           "../twins/spin.py","../feedback/echo.py","../photons/pixels.py"],evaluate,review)
