"""Independently read the original register after the observer detaches."""
from pathlib import Path
from . import recorder as r
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-recorder"
FILES = [*(D / p for p in ["protocol.md","recorder.py","test_recorder.py"]),
         f"rip_queue/studies/{NAME}.json", f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]
SIZES = [*range(1,17),30,31,32,62,63,64,126,127,128,255,256]
PARTS = ["tests",*map(str,SIZES)]


def columns(n):
    if n>16:
        return tuple(1<<j for j in range(n))
    # Alternate zero and one blocks to label all 2**n initial strings.
    ones = (1<<(1<<n))-1
    def column(w):
        return (ones//((1<<(2*w))-1))*(((1<<w)-1)<<w)
    return tuple(column(1<<j) for j in range(n))


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_recorder")
    n = int(part)
    x = columns(n)
    tape,live = r.collect(x)
    a,returned,(taps,swaps) = r.read(tape)
    broken = range(n) if n<=16 else sorted(set((0,n//2,n-1)))
    damage = [sum(u!=v for u,v in zip(x,r.read(tape,broken=j)[0])) for j in broken]
    # Remove the first travelling signal from the far end. Nothing reaches
    # the receiver before the nth record can depend on that bit.
    changed = (*x[:-1],0)
    other,_ = r.collect(changed)
    checks = {
        "recovery": a==x and returned==tape,
        "controlled": (tape,live)==r.collect(x,True),
        "deadline": other[1:]==tape[1:] and other[0]!=tape[0],
        "spent": (not any(live))==(n & (n+1)==0),
        "broken": min(damage)>0,
        "reversed": (r.read(tape[::-1])[0]==x)==(n==1),
        "travel": swaps==n*(n-1)
    }
    return dict(n=n, words=1<<n if n<=16 else n, exhaustive=n<=16,
                quiet=not any(live), first_hidden_until=n-1, damaged_outputs=damage,
                capture_swaps=(n-1)*(2*n-1), capture_xors=2*n,
                one_answer=dict(cnot=2*taps, swaps=2*swaps, controlled=n, travel=n-1),
                flags=[k for k,v in checks.items() if not v])


def review(rows):
    if sorted(r["n"] for r in rows.values() if "n" in r)!=SIZES:
        raise ValueError("Lengths")
    return dict(tests=rows["tests"]["tests"],
                complete=sum(r["words"] for r in rows.values() if r.get("exhaustive")),
                basis=sum(r["words"] for r in rows.values() if r.get("exhaustive")==False),
                silent=sorted(r["n"] for r in rows.values() if r.get("quiet")),
                flags=[k for k,r in rows.items() if r["flags"]])


if __name__=="__main__":
    run(NAME, PARTS, FILES, evaluate, review)
