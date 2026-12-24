"""Cross-visit transfer of a template phase, allowing whole rotations only."""
import sys
import unittest
from zipfile import ZipFile
import numpy as np
from rip_queue.science import evidence, verdict
from . import portal_readout as raw


def path(i):
    row = raw.AVAILABLE[i]
    return raw.ROOT / ("J1757-1854_" + row["utc"].replace(":", "_") + "_" +
                       row["url"].rstrip("/").split("/")[-1] + "_toas.zip")


def delay(par, mjd):
    """Approximate projected binary light time and periodic Einstein term in seconds."""
    turns = (mjd - par["T0"]) / par["PB"]
    anomaly = 2*np.pi*np.remainder(turns - .5*par["PBDOT"]*turns**2, 1)
    E = anomaly.copy()
    e = par["ECC"]
    for _ in range(10):
        E -= (E - e*np.sin(E) - anomaly) / (1 - e*np.cos(E))
    w = np.deg2rad(par["OM"] + par["OMDOT"]*(mjd - par["T0"])/365.25)
    return par["A1"]*((np.cos(E)-e)*np.sin(w) + np.sqrt(1-e*e)*np.sin(E)*np.cos(w)) + par["GAMMA"]*np.sin(E)


def periods(mjd):
    from astropy import units as u
    from astropy.time import Time
    from astropy.coordinates import SkyCoord, EarthLocation
    from astropy.utils import iers
    iers.conf.auto_download = False
    # Freeze the same archived RelBin ephemeris for every project and date.
    with ZipFile(path(0)) as f:
        lines = f.read("timing/RelBin/J1757-1854_RelBin.par").decode().splitlines()
    kv = {r.split()[0]: r.split()[1] for r in lines if r.strip()}
    if kv["UNITS"] != "TCB": raise ValueError("time scale")
    p = {k:float(kv[k]) for k in "PB T0 PBDOT ECC A1 OM OMDOT GAMMA PEPOCH F0 F1".split()}
    site = EarthLocation.from_geocentric(5109360., 2006852.5, -3238948., unit=u.m)
    sky = SkyCoord(kv["RAJ"], kv["DECJ"], unit=(u.hourangle, u.deg))
    t = Time(mjd, format="mjd", scale="utc", location=site)
    # Centre times shifted by +/- 2 s test the approximation of a common reference epoch.
    offsets = np.array([-.5,.5,-5.,5.,-2.5,-1.5,1.5,2.5])
    times = t + offsets*u.s
    bat = times.tcb + times.light_travel_time(sky, ephemeris="builtin")
    epoch = bat.mjd
    for _ in range(4):
        epoch = bat.mjd - delay(p,epoch)/86400
    dt = (bat[1::2] - bat[::2]).to_value(u.s)
    dx = np.diff(delay(p,epoch))[::2]
    base = 1e6/(p["F0"] + p["F1"]*(epoch[0]-p["PEPOCH"])*86400)
    rate = (dt-dx)/np.diff(offsets)[::2]
    values = base / rate
    return dict(spin=base, earth=base/dt[0], binary=values[0], wide=values[1],
                early=values[2], late=values[3])


def wrap(y, period):
    # A branch within 0.1 turn of half a rotation would be ambiguous.
    k = np.rint(y/period).astype(int)
    z = y-k*period
    if np.any(abs(z) >= .4*period):
        raise ValueError("unresolved pulse number")
    return k, z


def trial(i):
    r = raw.trial(i)
    with ZipFile(path(i)) as f:
        name = next(n for n in f.namelist() if n.endswith(".tim"))
        rows = raw.read(f,name,raw.AVAILABLE[i])
    ps = periods(float(np.median([float(t) for _, t, _ in rows.values()])))
    for c in r["comparisons"].values():
        if "trials" not in c: continue
        y = np.array(c["trials"]["0.0"]["signed_us"])
        c["corrected"] = {}
        for label, per in ps.items():
            n, z = wrap(y,per)
            if label == "binary":
                c["rotations"] = n.tolist()
                c["folded_us"] = z.tolist()
                c["forecasts"] = {
                    rho:raw.score(np.asarray(c["frequencies_MHz"]), z, np.array(row["errors_us"]))["holdout"]
                    for rho,row in c["trials"].items()}
            elif not np.array_equal(n,wrap(y,ps["binary"])[0]):
                raise ValueError("branch depends on period approximation")
            c["corrected"][label] = float(np.ptp(z))
    return dict(r, periods_us=ps)


def predict(samples, target):
    # Use one median per visit. Never train on a second integration in the test visit.
    by_visit = {}
    for q in samples:
        key = q["visit"] if q["visit"] != "unmatched" else q["index"]
        if q["index"] == target["index"] or key == target["visit"]: continue
        by_visit.setdefault(key, []).append([q["value"],q["value"]/q["period"]])
    if not by_visit: raise ValueError("no other visits")
    time, phase = np.median([np.median(v, axis=0) for v in by_visit.values()],axis=0)
    return dict(time=float(time),phase=float(phase*target["period"]))


def reduce(packets):
    records = {}
    groups = {}
    for params, files in packets:
        q = files["phase.json"]
        i = params["index"]
        if i in records or q["index"] != i or q["utc"] != raw.AVAILABLE[i]["utc"]:
            raise ValueError("recording")
        records[i] = q
        for pair,c in q["comparisons"].items():
            if "rotations" not in c: continue
            row = dict(index=i,visit=q["visit"],band=q["band"],period=q["periods_us"]["binary"],
                       value=float(np.median(c["folded_us"])))
            groups.setdefault(pair, []).append(row)
    if set(records)!=set(range(35)): raise ValueError("missing recording")
    results = {}
    for pair, rows in groups.items():
        training = [r for r in rows if r["visit"]!="unmatched"]
        for q in rows:
            c = records[q["index"]]["comparisons"][pair]
            label = "/".join([q["band"], "extra" if q["visit"]=="unmatched" else "matched", pair])
            a = results.setdefault(label, dict(rows=[],rotations=0,channels=0,peaks_us={},sum_scores={}))
            a["rotations"] += int(np.count_nonzero(c["rotations"]))
            a["channels"] += c["matched"]
            for k,v in c["corrected"].items():
                a["peaks_us"][k] = max(a["peaks_us"].get(k,0.),v)
            for rho, vals in c["forecasts"].items():
                a["sum_scores"][rho] = [x+y for x,y in zip(a["sum_scores"].get(rho,[0.]*3), vals)]
            held = predict(training,q)
            transfer = predict([r for r in training if r["band"] != q["band"]],q)
            a["rows"].append(dict(q,held_us={k:v-q["value"] for k,v in held.items()},
                                  other_band_us={k:v-q["value"] for k,v in transfer.items()}))
    for a in results.values():
        for key in ("held_us","other_band_us"):
            a[key]={k:float(np.sqrt(np.mean([r[key][k]**2 for r in a["rows"]]))) for k in ("time","phase")}
    return dict(groups=results,unavailable=raw.DISABLED,period_source=path(0).name)


if __name__=="__main__":
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets, hashes = parents("portal-phase")
        evidence("readings",dict(reduce(packets),inputs=hashes))
    else:
        from . import test_portal_phase
        suite = unittest.defaultTestLoader.loadTestsFromModule(test_portal_phase)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():raise ValueError("phase checks")
        evidence("phase",trial(int(sys.argv[1])))
    verdict("diagnostic")
