"""Fresh integrations. Preserve signed controls and all refinement results."""
from pathlib import Path

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import coulomb, scalar

HERE = Path(__file__).parent
T = HERE.parents[1]
FILES = [HERE/name for name in ("protocol.md", "forecast-push.json", "test_response.py",
                                 "scalar.py", "coulomb.py", "discrepancy.json",
                                 "challenge.md", "amend-push.json")]
FILES += [T/name for name in ("model.py", "precision.py", "stability.py", "transfer.py",
          "test_transport.py", "test_stability.py", "test_transfer.py", "stress/continuum.py")]
Q = (0., .1, .5, 1., 2.5, 2.65)
PARTS = ["tests", "reference"]
PARTS += [f"tensor-{i}-{n}" for n in (16, 32) for i in range(len(Q))]
PARTS += [f"pressure-{law}-{r}-{n}" for n in (96, 192) for r in (0, 1)
          for law in ("minimal", "half")]
PARTS += [f"pair-{m}-{b}-{n}" for m in (2, 5, 8) for b in (24, 36) for n in (64, 128, 256)]
PARTS += [f"check-{m}-36-{n}" for m in (1, 3, 5) for n in (128, 256)]


def reference():
    from ... import model, precision, stability
    from .. import continuum

    scaled = {}
    for term in ("plain", "space", "opposite", "both"):
        pair = model.Pair(.2, .02, 16, 6, term)
        scaled[term] = (pair.energy(1.)**2-1-.98**2)*16**4
    old = stability.negative_pole(16)
    limit = -float(precision.coefficients()[0])/continuum.normalization(48, .02)[1]
    form = [continuum.reading(q, 48) for q in (0., 2.5, 2.59951690178, 2.65)]
    root = continuum.zero(order=48)
    flags = []
    if abs(scaled["plain"]+5.12804e-5) > 1e-10 or abs(limit+4.96481e-5) > 1e-10:
        flags.append("transport")
    if not (-9.44e8 < old["root"] < -9.4e8 and old["slope"] < 0 < old["physical_slope"]):
        flags.append("old negative pole")
    if (abs(root-2.59951690178) > 1e-9 or not form[1]["minimal"] > 0 > form[3]["minimal"]
            or min(a["half"] for a in form) <= 0 or max(a["tensor_error"] for a in form) > 1e-9):
        flags.append("one-dimensional form")
    return dict(flags=flags, scaled=scaled, limit=limit, pole=old, root=root, form=form,
                branches=[scalar.spectrum(rho) for rho in (0., .01)])


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_response", *[__package__.rsplit(".", 2)[0]+".test_"+k
                     for k in ("transport", "stability", "transfer")])
    if part == "reference":
        return reference()
    key, *args = part.split("-")
    flags = []
    if key == "tensor":
        i, n = map(int, args)
        q = Q[i]
        t = scalar.tensor(q, n)
        poles = [scalar.reduced(q, n, rho) for rho in (0., .01)]
        if n == 32 and (t["mismatch"] > 1e-8 or not t["bare_xx"] < -.01 or
                        not all(p["minimal"] < 0 < p["half"] for p in poles)):
            flags.append("tensor")
        return dict(flags=flags, q=q, order=n, raw=t, poles=poles)
    if key == "pressure":
        law, strength, n = args
        result = scalar.pressure(law, int(strength)/100, int(n))
        disk = result["disks"][-1]
        if n == "192" and (abs(disk["integral"]) > 1e-5 or abs(disk["moment"]-result["D"]) > 1e-5
                           or not disk["low"] < 0 < disk["high"] or disk["omitted"] >= -.01):
            flags.append("pressure")
        return dict(flags=flags, **result)
    m, b, n = map(int, args)
    new = key == "check"
    result = coulomb.solve(m/10, n, b, (.5, 1.5, 3.5) if new else coulomb.TRANSFERS)
    errors = [abs(p["D"]-p["analytic"]) for p in result["points"]]
    for p in result["points"]:
        if p["z"] and max(abs(p[k]-p["analytic"]) for k in ("candidate", "direct")) > 1e-7:
            flags.append("closed trace")
    if n == 256 and (max(abs(result["energy"]+1), abs(result["trace"]), *errors) >= .002
                     or (not new and not result["points"][0]["extended"] < 0 < result["points"][0]["D"])
                     or result["matter"] < .99):
        flags.append("fermion")
    return dict(flags=flags, max_error=max(errors), **result)


def review(rows):
    flags = []
    zero = rows["tensor-0-32"]["poles"]
    for i, p in enumerate(zero):
        if abs(p["A"]-1) > 1e-9 or abs(p["first"]+p["second"]-p["minimal"]-p["half"]) > 1e-9:
            flags.append("forward")
        for law in ("minimal", "half"):
            if abs(p[law]-rows[f"pressure-{law}-{i}-192"]["D"]) > 1e-9:
                flags.append("moment input")
    exchange, box = [], []
    for n in (64, 128, 256):
        for size in (24, 36):
            a, b = [rows[f"pair-{m}-{size}-{n}"]["points"] for m in (2, 8)]
            exchange.extend(abs(x["D"]-y["D"]) for x, y in zip(a, b, strict=True))
            if abs(a[-1]["extended"]-b[-1]["extended"]) < .1:
                flags.append("tagged leg")
        for m in (2, 5, 8):
            a, b = [rows[f"pair-{m}-{size}-{n}"]["points"] for size in (24, 36)]
            box.extend(abs(x["D"]-y["D"]) for x, y in zip(a, b, strict=True))
    if max(exchange) > 1e-8 or max(box) > 1e-5:
        flags.append("exchange or box")
    small = [dict(z=z, **coulomb.compare(z, .5)) for z in (.1, .01, .001)]
    last = small[-1]
    if abs(last["z"]**2*.25*last["printed"]+2) > .005 or abs(last["trace"]-3) > .005:
        flags.append("small transfer")
    return dict(flags=flags, exchange=max(exchange), box=max(box), small=small,
                tensor_errors={str(n): max(rows[f"tensor-{i}-{n}"]["raw"]["mismatch"]
                                            for i in range(len(Q))) for n in (16, 32)})


if __name__ == "__main__":
    run("transverse-stress", PARTS, FILES, evaluate, review)
