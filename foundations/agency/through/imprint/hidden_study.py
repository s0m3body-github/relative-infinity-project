"""Independent finite ball and spectral tests of parallel count records."""
from .batch import submit,tests
from .hidden import solve

CASES = [(n,b) for n in range(1,25) for b in sorted({0,1,2,3,n//8,(n-1)//2})
         if 2*b<n]+[(n,n//8) for n in (32,48,64,96,128,192,256,512,1024,2048,4096)]
PARTS = list(map(str,range(len(CASES))))


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.imprint.test_hidden")
    return solve(*CASES[int(k)])


def review(rows):
    a = [rows[k] for k in PARTS]
    return dict(flags=[],tests=rows["tests"]["tests"],cases=len(a),gap=max(x["gap"] for x in a),
                words=sum(x["details"].get("direct",{}).get("paths",0) for x in a),
                duals=2*sum("edge" in x["details"] for x in a),primary=[
                    [x["n"],x["ceiling"],x["log_cap"],x["edge"],x["prior"]["joint"],
                     x["prior"]["edge"]] for x in a if x["b"]*8==x["n"]])


if __name__=="__main__":
    submit("hidden",PARTS,["hidden.py","test_hidden.py","balls.md"],evaluate,review)
