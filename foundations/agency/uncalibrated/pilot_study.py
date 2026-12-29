"""Blockwise calibration. Incomplete triples are discarded before both controllers."""
from fractions import Fraction as F
from .batch import plain,submit,tests
from .channel import R
from .pilot import stream,trial

LENGTHS = (1,2,3,4,8,16,32,64,96,128,192,256)
PARTS = [s+str(n) for s in "AL" for n in LENGTHS]+["S"+str(n) for n in range(2,15)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.uncalibrated.test_pilot","foundations.agency.uncalibrated.test_channel")
    n = int(k[1:])
    row = stream(n) if k[0]=="S" else trial(n,R if k[0]=="A" else F(1))
    return plain(dict(flags=[],**row))


def review(rows):
    flags = []
    for s in "AL":
        for key in ("ends","triple","compressed"):
            curve = [F(rows[s+str(n)][key]) for n in LENGTHS]
            if curve!=sorted(curve):
                flags.append([s,key])
    return dict(flags=flags,tests=rows["tests"]["tests"],first=rows["L1"],second=rows["L2"],
                allSigns=sum(2**n for n in range(2,15)),
                sampledBest={s:[n for n in LENGTHS if F(rows[s+str(n)]["triple"])>
                                F(rows[s+str(n)]["ends"])] for s in "AL"})


if __name__=="__main__":
    submit("lawclock",PARTS,["pilot.py","test_channel.py","test_pilot.py","lawpair.json"],evaluate,review)
