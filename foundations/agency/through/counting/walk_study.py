"""Joint projection, every report and every placement of the flips on small arrays."""
from .batch import submit,tests
from .walk import audit

CASES = [(n,b) for n in range(1,10) for b in range((n+1)//2)]
CASES += [(n,(n-d)//2) for n in (16,32,64,128,256,512,1024,2048,4096)
          for d in (2,4,8,n//4,3*n//4)]
CASES = list(dict.fromkeys(CASES))
PARTS = list(map(str,range(len(CASES))))


def evaluate(part):
    if part=="tests":
        return tests("foundations.agency.through.counting.test_walk")
    return audit(*CASES[int(part)])


def review(rows):
    a = [rows[k] for k in PARTS]
    return dict(flags=[k for k in PARTS if rows[k]["flags"]],tests=rows["tests"]["tests"],
                cases=len(a),words=sum(r["words"] for r in a),error=max(r["error"] for r in a),
                primary=[r for r in a if r["n"]==1024])


if __name__=="__main__":
    submit("walk",PARTS,["walk.py","test_walk.py","rate.py","window.py",
           "../imprint/serial.py","../imprint/slot.py","../keeper/audit.py","../keeper/wire.py",
           "../keeper/bit.py","../twins/route.py","../twins/spin.py","../feedback/echo.py",
           "../photons/pixels.py"],evaluate,review)
