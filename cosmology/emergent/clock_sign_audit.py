"""Replay both sign records. The default verification needs only Python 3.10+."""
import argparse
import json
from math import hypot, isclose, sqrt
from pathlib import Path
from . import clock_bounds

HERE = Path(__file__).parent


def results(stem):
    data = json.loads((HERE/(stem+"_results.json")).read_bytes())
    if data["flags"] or data["audit"]["flags"]:
        raise ValueError("unresolved record")
    return data["results"]


def cells(rows):
    out = {}
    for block in range(8):
        row = rows[f"cells-{block}"]
        indices = {str(i) for i in range(8*block, 8*block+8)}
        if (row["flags"] or (row["count"], row["order"]) != (64, 24) or
                set(row["thousandths"]) != indices):
            raise ValueError("incomplete or mislabelled cover")
        for i, pair in row["thousandths"].items():
            if len(pair) != 2 or any(type(v) is not int or v <= 0 for v in pair):
                raise ValueError("undecided sign")
            out[i] = pair
    return out


def verify_cells(rows, start=0, stop=64):
    old = cells(rows)
    new = clock_bounds.prove(start, stop)
    if new["flags"] or new["thousandths"] != {str(i): old[str(i)] for i in range(start, stop)}:
        raise ValueError("rational proof differs from archive")
    return new["thousandths"]


def tones(rows):
    raw = json.loads((HERE/"clock_directions_results.json").read_bytes())["panels"]["matched_384"]
    previous = None
    for key in ("0.16", "0.08", "0.04", "0.02", "0.01", "0.005", "0.0025"):
        a, b = raw[key]["target"], raw[key]["lower"]
        u, v = a["delta"], b["delta"]/100
        z = rows[key]
        rms = hypot(u, v)/sqrt(2)
        resolved = bool(a["resolved"] and b["resolved"])
        if (z["tangent"] != u or not isclose(v, z["contamination"], rel_tol=1e-14)
                or (a["slope"], b["slope"]) != (.2659597554, .24)
                or z["resolved"] != resolved or not isclose(rms, z["rms"], rel_tol=1e-14)):
            raise ValueError("altered tone or resolution")
        if previous is not None and resolved:
            if not (isclose(previous[0]/u, z["pure_ratio"], rel_tol=1e-14) and
                    isclose(previous[1]/rms, z["mixed_ratio"], rel_tol=1e-14)):
                raise ValueError("incorrect halving factor")
        elif "mixed_ratio" in z or "pure_ratio" in z:
            raise ValueError("unresolved ratio")
        previous = (u, rms) if resolved else None
    return dict(halving=rows["0.01"]["mixed_ratio"],
                unresolved=[k for k, v in rows.items() if not v["resolved"]])


def rational():
    old = results("clock_bounds")
    values = verify_cells(old)
    minima = list(map(min, zip(*values.values())))
    if minima != [1652, 49393] or not clock_bounds.prove(0, 1, 1, 1)["flags"]:
        raise ValueError("incorrect minima or missing adverse control")
    return dict(cells=len(values), lower_thousandths=minima, tones=tones(old["two-tones"]["rows"]))


def arb_cover():
    from flint import arb, ctx
    from . import clock_fourth as f
    archive = results("clock_fourth")
    with ctx.workprec(88):
        leaves = 0
        for i in range(16):
            expected = archive[f"sign-{i}"]
            fresh = f.cover(i, 16)
            if (fresh["flags"] or fresh["segment"] != [i, 16] or fresh["segment"] != expected["segment"]
                    or fresh["passed"] != expected["passed"] or
                    not all(arb(x).overlaps(arb(y)) and arb(x) > 0
                            for x, y in zip(fresh["lower"], expected["lower"], strict=True))):
                raise ValueError("changed adaptive cover")
            leaves += fresh["passed"]
        if leaves != 20:
            raise ValueError("wrong number of leaves")
    # Use a fixed cover, changed precision, and record each new pair separately.
    with ctx.workprec(160):
        fixed = []
        for i in range(64):
            box = arb.pi()*arb(i).union(arb(i+1))/128
            pair = f.margins(box)
            if not all(x > 0 for x in pair):
                raise ValueError(f"unresolved fixed interval {i}")
            fixed.append([x.lower().str(16) for x in pair])
    return dict(original_leaves=leaves, fixed_bits=160, fixed_lower=fixed)


def identities():
    """Probe the handwritten reduction against direct polylog differentiation."""
    from flint import arb, ctx
    from . import clock_fourth as f
    with ctx.workprec(144):
        for i in range(151):
            a = arb.pi()*i/300
            s, w = a.sin(), a.cos()
            P = arb.pi()**2/3-a*a
            L = a*(arb.pi()**2-a*a)/6
            p = (P**2/8+(arb.pi()**2-3)*P/6-arb.pi()**4/90+P/2)/3
            N, dn, H, dh, F, df = f._numerators(a)
            c2, c4 = [j*w*N+s*dn for j in (2, 4)]
            g = F-4*s*s*H
            dg = df+12*s*(s*s-2*w*w)*p-2*s**3*P
            d2 = 3*w*p*c2+s*L*c4+s*s*N*(3*p-P/2)
            d4 = g*c4-s*N*dg
            original = f.margins(a)
            if not (H.overlaps(3*w*p+s*L) and dh.overlaps(-2*w*L-s*(3*p-P/2))
                    and original[0].overlaps(d2) and original[1].overlaps(d4)
                    and g > 0 and c2 > 0 and d2 > 0 and d4 > 0 and p < arb(1)/8+6*w):
                raise ArithmeticError(f"factorization at {i}")
            if i and not (df < -s*(78*w+3+2*N) and dg < -s*(6*w+arb(3)/2+2*N)):
                raise ArithmeticError(f"derivative estimate at {i}")
    return dict(points=151, endpoints=True)


def coefficients():
    from flint import arb, ctx
    from . import clock_fourth as f
    supplied = {".4": -398.0441, ".6": -40.8050, ".85": -6.8639, "1": -3.3874,
                "matched": -1.78015, "1.5": -3.9636}
    with ctx.workprec(160):
        answer = f.example()
        table = {}
        for key, reference in supplied.items():
            a = answer["angle"] if key == "matched" else arb(key)
            value = f.temporal(a)
            table[key] = dict(T=value.str(20), supplied=reference,
                              difference=float(value)-reference)
        r = arb(".24")
        c = (r*r-1)*(answer["A"]*r*r-answer["J"])
        if not (abs(answer["A"]-arb("39.02501904")) < arb("1e-8") and
                abs(c-arb(".48305")) < arb("1e-5")):
            raise ValueError("pair or tone coefficient")
        return dict(coefficients=table, A=answer["A"].str(20), off_tangent=c.str(20))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--arb", action="store_true", help="also check with python-flint 0.9.0")
    args = parser.parse_args()
    report = rational()
    if args.arb:
        report.update(arb=arb_cover(), identities=identities(), comparison=coefficients())
    print(json.dumps(report, indent=2))
