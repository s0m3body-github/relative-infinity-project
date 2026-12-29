"""Exhaust every Boolean gate. Split by invariant layer sizes, never by label."""
from .batch import submit,tests
from .pixels import compare
from .instrument import audit

PARTS = [str(n) for n in range(35)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.photons.test_pixels")
    return compare(*divmod(int(k),7))


def pool(rows):
    out = {k:sum(r[k] for r in rows) for k in ("classes","change")}
    out["uncertain"] = list(map(sum,zip(*(r["uncertain"] for r in rows),strict=True)))
    for k in ("entropy_gap","change_gap","same_change"):
        out[k] = max((r[k] for r in rows),key=lambda r:r.get("gap",-1))
    return out


def review(rows):
    data = [rows[k] for k in PARTS]
    gates = sum(r["gates"] for r in data)
    levels = [pool(list(group)) for group in zip(*(r["levels"] for r in data),strict=True)]
    inst = audit()
    flags = []
    if levels[-1]["classes"]!=gates or gates!=65536 or levels[0]["classes"]!=700:
        flags.append("incomplete")
    if levels[2]["change"] or not levels[0]["change"] or not levels[0]["uncertain"][0]:
        flags.append("profile")
    if inst["largest"]>0.001:
        flags.append("matrix")
    return dict(flags=flags,tests=rows["tests"]["tests"],gates=gates,
                levels=levels,instrument=inst)


if __name__=="__main__":
    submit("lightpixels",PARTS,["pixels.md","pixels.py","test_pixels.py",
           "instrument.py","Detector_bias_countrate.csv"],evaluate,review)
