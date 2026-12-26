"""Compare a gate simulation with the predicted echo disk and work cost."""
from itertools import product
from math import pi
from pathlib import Path
import numpy as np
from . import extension as e
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-echo"
FILES = [*(D / p for p in ["replacement.md","loop.json","extension.md","loop.py","extension.py","test_extension.py","test_loop.py","test_rule.py","rule.py"]),
         f"rip_queue/studies/{NAME}.json", f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]

PARTS = (["tests","bad","unit","origin","negative","imag"]+
         [f"disk-{i}" for i in range(16)]+[f"random-{i}" for i in range(12)])
TOL = 1e-11


def cases(part):
    direct = {"origin":0., "unit":1., "negative":-1., "imag":1j}
    if part in direct:
        yield e.unitary(direct[part]), direct[part]
    elif part.startswith("disk-"):
        theta = int(part.split("-")[1])*pi/8
        for r in range(1,17):
            h = r/16*np.exp(1j*theta)
            h /= max(1., abs(h))
            yield e.unitary(h), h
    elif part.startswith("random-"):
        rng = np.random.default_rng([260126,int(part.split("-")[1])])
        for _ in range(32):
            q, _ = np.linalg.qr(rng.standard_normal((6,6))+1j*rng.standard_normal((6,6)))
            w = np.eye(8, dtype=complex)
            w[np.ix_([1,2,3,5,6,7],[1,2,3,5,6,7])] = q
            yield e.unitary(1)@w, None
    else:
        raise ValueError(part)


def evaluate(part):
    if part == "tests":
        return tests(*[__package__+".test_"+k for k in ("extension","rule","loop")])
    if part == "bad":
        u = e.unitary(1) @ np.eye(8)[[0,4,2,3,1,5,6,7]]
        x = e.channel_error(u)
        return dict(error=x, flags=[] if x>.1 else ["wrong blank unobserved"])
    base = e.unitary(1)
    data, errors, count = [], [], 0
    for u,h in cases(part):
        errs = [e.channel_error(u), np.max(abs(u[:,[0,4]]-base[:,[0,4]]))]
        for p,c,g in product((.25,.5,.75),(0,1),(0,1)):
            k = e.overlap(u,c)
            if h is not None:
                errs.append(abs(k-(h.conjugate() if c else h)))
            fringe = (1-k)/2
            target = 1-2*p*(1-p)*(1-fringe.real)
            errs.append(max(0.,abs(fringe-.5)-.5))
            for early, keep in ((True,True),(False,True),(True,False),(False,False)):
                z = e.perform(u,p,c,g,early,keep)
                errs.extend([abs(z["norm"]-1), abs(z["F"]-(target if early and keep else 1)),
                             abs(z["decision"]-.5*keep), abs(z["rule"]-c),
                             abs(z["blank"]-(1-.5*keep)), abs(z["joint"]-(1-.5*keep)),
                             abs(complex(*z["fringe"])-(fringe if early and keep else 1))])
                if early and keep and p==.5 and c==g==0:
                    data.append([float(k.real),float(k.imag),z["F"],z["blank"],*z["fringe"]])
            # Hold the recovery fixed independently of the forward realization.
            control = e.perform(u,p,c,g,True,inverse=base)
            errs.append(abs(control["F"]-(1-2*p*(1-p))))
            a = e.perform(u,p,c,g,True,phase=True)
            errs.append(abs(complex(*a["fringe"])+fringe))
            count += 6
        if not np.all(np.isfinite(errs)):
            raise ValueError("Nonfinite echo")
        errors.append(float(max(errs)))
    return dict(gates=len(data), returns=count, sample=data, maximum=max(errors),
                flags=[] if errors and max(errors)<TOL else ["unitary or return"])


def review(rows):
    if set(rows)!=set(PARTS):
        raise ValueError("Incomplete echo family")
    checks = [v for v in rows.values() if "sample" in v]
    if sum(v["gates"] for v in checks)!=644:
        raise ValueError("Incomplete unitary trials")
    return dict(tests=rows["tests"]["tests"], gates=sum(v["gates"] for v in checks),
                returns=sum(v["returns"] for v in checks), maximum=max(v["maximum"] for v in checks),
                examples={k:rows[k]["sample"][0] for k in ("unit","negative","origin","imag")},
                flags=[])


if __name__=="__main__":
    run(NAME, PARTS, FILES, evaluate, review)
