"""Challenge the counting pointer using complete returns and phase-sensitive controls."""
from .batch import submit,tests
from .meter import scan

N = (1,2,3,4,5,8,16,24,32,48,64,96,128,192,256,512,1024,2048,4096)
CASES = [(n,b) for n in N for b in sorted({0,1,n//8,n//4}) if 2*b<n]
PARTS = list(map(str,range(len(CASES))))


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.imprint.test_meter")
    return scan(*CASES[int(k)],7200+int(k))


def review(rows):
    a = [rows[k] for k in PARTS]
    return dict(flags=[],tests=rows["tests"]["tests"],cases=len(a),
                full=sum(len(x["physical"]) for x in a),checks=sum(x["checks"] for x in a),
                error=max(x["error"] for x in a),primary=[
                    [x["n"],x["b"],x["rows"]["sine"]["local"],x["rows"]["sine"]["joint"],
                     x["rows"]["flat"]["joint"],x["rows"]["alternating"]["joint"]]
                    for x in a if x["n"]>=8 and x["b"]*8==x["n"]])


if __name__=="__main__":
    submit("meter",PARTS,["meter.py","test_meter.py"],evaluate,review)
