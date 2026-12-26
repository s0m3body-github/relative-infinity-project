"""Portable checks of the stress archive. No imports from the production solver."""
from math import atan, atanh, cos, fsum, log, pi, sin, sqrt


def check(ok, label):
    if not ok:
        raise ValueError(f"Transverse stress discrepancy at {label}")


def close(x, y, label, tol=1e-8):
    check(abs(x-y) < tol, label)


def planar(rows):
    mass = .98
    s = mass**2
    level = log((1+mass)/(1-mass))/mass
    norm = (1/(1-s)-level/2)/s
    comparisons = []
    for i, rho in enumerate((0., .01)):
        spec = rows["reference"]["branches"][i]
        close(spec["rho"], rho, "slope choice")
        close(spec["slope"], norm*(1-rho), "pole normalization")
        other = spec["extra"]
        if i:
            check(other < 0 and spec["other_slope"] < 0, "second residue")
            u = sqrt(-other)
            close(2*atan(u)/u-level, rho*norm*(other-s), "negative pole")
        else:
            check(other is None, "additional pole")
        for j, q in enumerate((0., .1, .5, 1., 2.5, 2.65)):
            row = rows[f"tensor-{j}-32"]
            close(row["q"], q, "transfer")
            raw, base, p = row["raw"], row["poles"][0], row["poles"][i]
            close(raw["bare_xx"], -level/norm, "omitted contact")
            close(raw["xx"], 0, "longitudinal cancellation")
            close(raw["time"]+raw["yy"], 2*(s+q*q/4)*base["A"], "tensor decomposition")
            close(raw["yy"], -q*q*base["minimal"]/2, "transverse component")
            close(raw["yy"]-raw["shift"], -q*q*base["half"]/2, "improvement")
            close(p["A"]*(1-rho), base["A"]-rho, "source normalization")
            close(p["first"]+p["second"], p["minimal"]+p["half"], "separate leg changes")
            check(p["minimal"] < 0 < p["half"], "sign")
            for law in ("minimal", "half"):
                close(p[law]*(1-rho), base[law]+rho, "subtracted vertex")
                if j:
                    continue
                close(p["A"], 1., "forward normalization")
                disk = rows[f"pressure-{law}-{i}-192"]["disks"][-1]
                close(disk["integral"], 0, "von Laue", 1e-5)
                close(disk["moment"], p[law], "pressure moment", 1e-5)
                close(disk["omitted"], -level/norm/(1-rho)/(2*mass), "pressure contact", 1e-5)
                check(disk["low"] < 0 < disk["high"], "pressure signs")
        forward = rows["tensor-0-32"]["poles"][i]
        comparisons.append(dict(rho=rho, extra=other, before=forward["minimal"], after=forward["half"]))
    return comparisons


def field_trace(z, m):
    """Independent midpoint integration of the angular mean for a 1s density."""
    mu = m*(1-m)
    if z == 0:
        return 1/mu-1
    # Change variables on the two shifted Coulomb denominators.
    def integrand(phi):
        v = 1+z*sin(phi)/4
        shift = z*(1-2*m+cos(phi))/4
        return v/(v*v+shift*shift)**2
    def mean(n):
        return fsum(integrand((i+.5)*pi/n) for i in range(n))/n
    avg = (4*mean(512)-mean(256))/3
    a, b = [1/(1+(z*c/2)**2) for c in (1-m, m)]
    return (pi/(4*z)*(a*a+b*b-2*avg)-(1-2*m)*(a-b)/z**2)/mu


def coulomb(rows):
    peak, held, difference = [], [], []
    for name, row in rows.items():
        if not name.startswith(("pair-", "check-")):
            continue
        kind, first, box, mesh = name.split("-")
        m = int(first)/10
        mu = m*(1-m)
        check((row["mass"], row["box"], row["mesh"]) == (m, int(box), int(mesh)), "input")
        close(row["mu"], mu, "reduced mass")
        close(row["matter"]+row["field"], row["trace"], "trace budget")
        targets = (.5, 1.5, 3.5) if kind == "check" else (0., .25, 1., 2.)
        check([p["z"] for p in row["points"]] == list(targets), "momentum coverage")
        if mesh == "256":
            close(row["energy"], -1., "eigenvalue", .002)
            close(row["trace"], 0., "pressure", .002)
            check(row["matter"] > .99 and row["field"] < -.99, "missing field")
        for p in row["points"]:
            z = p["z"]
            expected = field_trace(z, m)
            close(p["analytic"], expected, "electrostatic integral")
            close(p["extended"], p["D"]-8*p["density"], "extra curvature operator")
            if z:
                nu = (1-z*z*mu/4)/(z/2)
                change = 4/(mu*z**3)*(1/nu**2-1/nu)*(1-atan(nu)/nu)
                close(p["printed"]-p["candidate"], change, "printed control")
                close(p["candidate"], expected, "candidate", 1e-7)
                close(p["direct"], expected, "angular integral")
            else:
                check(p["printed"] is None and p["extended"] < 0 < p["D"], "forward sign")
            if mesh == "256":
                close(p["D"], expected, "wavefunction", .002)
                peak.append(abs(p["D"]-expected))
                if kind == "check":
                    held.append(abs(p["D"]-expected))
                    difference.append(abs(p["candidate"]-p["analytic"]))
    check(len(held) == 9 and len(peak) == 33, "grid coverage")
    return max(peak), max(held), max(difference)


def verify(data):
    rows = data["results"]
    check(not data["flags"] and rows["tests"]["tests"] == 19, "controls")
    old = rows["reference"]
    close(old["scaled"]["plain"], -5.12804e-5, "old pitch", 1e-10)
    close(old["limit"], -4.96481e-5, "zone limit", 1e-10)
    check(old["pole"]["root"] < 0 and old["pole"]["slope"] < 0 < old["pole"]["physical_slope"],
          "old temporal branch")
    close(old["root"], 2.59951690178, "elastic zero")
    check(old["form"][1]["minimal"] > 0 > old["form"][3]["minimal"]
          and min(x["half"] for x in old["form"]) > 0, "one-dimensional response")
    maximum, held, delta = coulomb(rows)
    point = rows["pair-5-24-256"]["points"][1]
    small = data["audit"]["small"][-1]
    close(small["z"]**2*small["printed"]/4, -2, "small transfer divergence", .005)
    close(small["trace"], 3., "finite limit", .005)
    return dict(comparisons=planar(rows), maximum_error=maximum, new_grid_error=held,
                new_analytic_error=delta, printed=point["printed"], trace=point["analytic"])
