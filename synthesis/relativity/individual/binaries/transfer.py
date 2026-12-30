"""Carry the frozen orbital kernel to binaries that no earlier study in this project used."""
from itertools import product
import json
from math import pi, radians, sqrt
from pathlib import Path
import sys
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from simulator.world import Orbit

HERE = Path(__file__).parent
DATA = json.loads((HERE/"inputs.json").read_bytes())
T_SUN, DAY, YEAR = 4.925490947e-6, 86400., 31557600.
SAMPLES = (4096, 8192, 16384)


def pk_masses(days, e, advance, gamma):
    """Same two equations as stress/delay/records.py, in seconds."""
    n = 2*pi/(days*DAY)
    total = (radians(advance)/YEAR*(1-e*e)/(3*n**(5/3)))**1.5
    u = gamma*n**(1/3)/(e*total**(2/3))
    f = 2*u/(1+sqrt(1+4*u))
    return total*(1-f), total*f


def rates(days, e, m1, m2):
    o = Orbit(m1, m2, days*DAY, e)
    stored = [o.rate(samples=k) for k in SAMPLES]
    ratio = o.power_ratio(SAMPLES[-1])
    # Prompt emission is the same work with unit retained power.
    speed = ((m1+m2)*2*pi/(days*DAY))**(1/3)
    return dict(stored=stored[-1], prompt=stored[-1]/ratio, retained_power=ratio,
                sampling=stored, resolved=abs(stored[-1]-stored[-2]) <= 1.e-9*abs(stored[-1]), speed=speed, omitted_first_order=speed**2)


def regression():
    r = DATA["regression"]
    z = rates(r["days"], r["e"], *pk_masses(r["days"], r["e"], r["advance_deg_yr"], r["gamma_s"]))
    errors = dict(stored=z["stored"]*1e15-r["stored_fs"], prompt=z["prompt"]*1e15-r["reference_fs"])
    return dict(**errors, ok=max(map(abs, errors.values())) <= r["tolerance_fs"])


def system(s):
    if "masses_solar" in s:
        (a, da), (b, db) = s["masses_solar"]
        central = (a*T_SUN, b*T_SUN)
        corners = [((a+i*da)*T_SUN, (b+j*db)*T_SUN) for i, j in product((-2, 2), repeat=2)]
        basis = "printed masses"
    else:
        (w, dw), (g, dg) = s["advance_deg_yr"], s["gamma_s"]
        central = pk_masses(s["days"], s["e"], w, g)
        corners = [pk_masses(s["days"], s["e"], w+i*dw, g+j*dg) for i, j in product((-2, 2), repeat=2)]
        basis = "periastron advance and Einstein delay"
    mid = rates(s["days"], s["e"], *central)
    if not mid["resolved"]:
        raise ArithmeticError("unresolved orbital sampling "+s["name"])
    edge = [rates(s["days"], s["e"], *m) for m in corners]
    rows = []
    for p in s["points"]:
        band = [p["observed"]-2*p["lower_error"], p["observed"]+2*p["upper_error"]]
        row = dict(setting=p["setting"], observed=p["observed"], band=band)
        for law in ("prompt", "stored"):
            x = mid[law]
            lo, hi = min(z[law] for z in edge), max(z[law] for z in edge)
            err = p["upper_error"] if x > p["observed"] else p["lower_error"]
            row[law] = dict(prediction=x, signed_residual=x-p["observed"],
                            residual_in_errors=(x-p["observed"])/err,
                            central=band[0] <= x <= band[1], interval=[lo, hi],
                            range=hi >= band[0] and lo <= band[1])
        width = (p["lower_error"]+p["upper_error"])/2
        row["law_difference"] = mid["stored"]-mid["prompt"]
        row["law_difference_in_errors"] = row["law_difference"]/width
        row["error_reduction_for_two_error_separation"] = 2*width/abs(row["law_difference"]) if row["law_difference"] else None
        rows.append(row)
    return dict(name=s["name"], source=s["source"], conditional=bool(s.get("conditional")),
                mass_basis=basis, masses_solar=[m/T_SUN for m in central],
                retained_power=mid["retained_power"], speed=mid["speed"],
                omitted_first_order=mid["omitted_first_order"],
                published_reference=s["published_reference"],
                published_reference_minus_prompt=None if s["published_reference"] is None
                else s["published_reference"]-mid["prompt"],
                readings=rows, caveats=s["caveats"])


def main():
    check = regression()
    systems = [system(s) for s in DATA["systems"]]
    count = {law: dict(central=0, range=0, points=0, conditional_central=0) for law in ("prompt", "stored")}
    split = []
    for s in systems:
        for r in s["readings"]:
            for law in count:
                c = count[law]
                c["points"] += 1
                c["range"] += r[law]["range"]
                c["conditional_central" if s["conditional"] else "central"] += r[law]["central"]
            if r["prompt"]["central"] != r["stored"]["central"] or r["prompt"]["range"] != r["stored"]["range"]:
                split.append([s["name"], r["setting"]])
    evidence("transfer", dict(
        sources={k: sha(HERE/k) for k in ("inputs.json", "transfer.py")},
        frozen=DATA["frozen"], status=DATA["status"], criterion=DATA["criterion"],
        unit="dimensionless orbital period derivative, s/s",
        regression=check, counts=count, laws_disagree=split, systems=systems,
        level="Candidate for level 3 only. The targets were public, so no level 4 claim.",
        omitted="First post-Newtonian radiation terms of relative size speed squared, listed per system."))
    passed = check["ok"] and all(r[law]["central"] for s in systems for r in s["readings"] for law in count)
    verdict("diagnostic" if passed else "gap")


if __name__ == "__main__":
    main()
