"""Test the two-tag law, including a side channel that defeats it."""
from .batch import submit,tests
from .mark import gates,scan

PARTS = [str(n) for n in range(49)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.twins.test_mark")
    n = int(k)
    return gates(n) if n<16 else scan(n-16)


def review(rows):
    v = [rows[k] for k in PARTS]
    gates = [r for t in v[:16] for r in t["rows"]]
    frontier = []
    for d in (0.,.25,.5,1.):
        q = [r[1] for r in gates if r[0]==d]
        frontier.append([d,len(q),min(q),max(q)])
    return dict(flags=[] if sum(r[1] for r in frontier)==256 else ["incomplete"],
                tests=rows["tests"]["tests"],sectors=frontier,ideal=v[16]["results"],
                loss=[[row["loss"],row["lower"]] for row in v[16::4]],
                error=max(r["error"] for r in v))


if __name__=="__main__":
    submit("twinmark",PARTS,["tagged.md","mark.py","test_mark.py","spin.py","route.py",
           "../feedback/echo.py","../photons/pixels.py"],evaluate,review)
