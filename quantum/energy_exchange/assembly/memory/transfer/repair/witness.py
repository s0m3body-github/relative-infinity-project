"""Diagnose adding one cut before period eleven. Distinct rails are numbered 1 and 2."""
from functools import lru_cache
import json
from itertools import product
from pathlib import Path
from .. import passage as p
from . import block as b
from .segment import propagated, EDGES


@lru_cache(None)
def residue(first, second):
    # The correction completes a logical triple exactly where the two rails agree
    # on a nonzero binary component of the physical Pauli error.
    return "".join(p.AXIS[x & u, z & v] for (x, z), (u, v) in
                   zip(map(p.XZ.get, first), map(p.XZ.get, second)))


def verify(first, second):
    out = residue(first, second)
    err = 0.
    for a, c, expected in zip(first, second, out):
        x, z = (u+2*v for u, v in zip(p.XZ[a], p.XZ[c]))
        row = b.transmit(x, z, full=True)
        err = max(err, row["undo"], row["drift"], abs(row["kept"]-1),
                  abs(row["bell"]-int(expected == "I")))
        # Cancel exactly the predicted logical word and check reference restoration.
        u, v = p.XZ[expected]
        check = b.transmit(x ^ (127*u), z ^ (127*v), full=True)
        err = max(err, abs(check["bell"]-1))
    return err


def audit(cut):
    delayed = propagated(11)+["IIII"]*26
    early = propagated(cut)+["IIII"]*(26*(12-cut))
    middle = ["IIII"]*(26*cut)+propagated(11-cut)+["IIII"]*26
    final = ["IIII"]*(26*11)+propagated(1)
    events = [(j+1, i) for j, edge in enumerate(EDGES*12) for i in edge]
    assert len(early) == len(delayed) == len(middle) == len(final) == len(events)
    assert p.push("XIII", EDGES*11) == (1, "IXII")
    assert p.push("ZIII", EDGES*11) == (1, "IZII")

    @lru_cache(None)
    def advance(word):
        return p.push(word, EDGES*(11-cut))[1]

    changes = {k: 0 for k in ("help", "hurt", "both", "neither")}
    witnesses = {}
    for i, j in product(range(len(events)), repeat=2):
        late = residue(delayed[i], delayed[j])
        at = residue(early[i], early[j])
        end = residue(final[i], final[j])[0]
        before = late[1] if end == "I" else end
        after = advance(at)[1] if at != "IIII" else residue(middle[i], middle[j])[1]
        if end != "I":
            after = end
        key = ("neither" if after == "I" else "hurt") if before == "I" else (
               "help" if after == "I" else "both")
        changes[key] += 21
        if key in ("hurt", "help") and key not in witnesses:
            err = max(verify(r[i], r[j]) for r in (early, middle, delayed, final))
            witnesses[key] = dict(events=[events[i], events[j]], at_cut=[early[i], early[j]],
                                  early_logical=at, carried=advance(at),
                                  later=[middle[i], middle[j]],
                                  delayed=[delayed[i], delayed[j]], late_logical=late,
                                  before=before, after=after, error=err)
            assert err < 1e-10

    # Compare independently against the derivatives in the complete noise polynomials.
    data = json.loads((Path(__file__).parent/"segment.json").read_text())["results"]
    def loss(cuts):
        return sum(data[a+str(j)]["pieces"][i]["two"]
                   for a in "XYZ" for i, j in zip(cuts, cuts[1:]))//2
    assert changes["help"]+changes["both"] == loss([0, 11, 12])
    assert changes["hurt"]+changes["both"] == loss([0, cut, 11, 12])
    return dict(cut=cut, **changes, hurt_case=witnesses.get("hurt"), help_case=witnesses.get("help"),
                leading=changes["hurt"]-changes["help"], flags=[])
