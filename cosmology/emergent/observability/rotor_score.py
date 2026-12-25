"""Score signed receiver records. The angle diagnostics never enter decoding."""
import json
import unittest
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import rotor

EPS = 1e-6


def when(mask,start=2.):
    idx = np.flatnonzero(mask)
    return float(idx[0]/8+start) if idx.size else None


def crossing(track,threshold,err,start):
    y = np.asarray(track)
    return dict(possible=when(y+err>threshold,start), definite=when(y-err>threshold,start))


def compare(positive,negative):
    """Each entry is a 49 by channel array and a single numerical allowance."""
    pairs,paths = [],[]
    for i,(a,ea) in enumerate(positive):
        for j,(b,eb) in enumerate(negative):
            delta = a[16:]-b[16:]
            t,m = np.unravel_index(abs(delta).argmax(),delta.shape)
            critical = float(delta[t,m])
            sigma = ea+eb
            paths.append(np.maximum.accumulate(abs(delta).max(axis=1))-sigma)
            pairs.append(dict(i=i,j=j,signed=critical,t=float(2+t/8),channel=int(m),
                              low=abs(critical)-sigma,high=abs(critical)+sigma))
    return dict(first=when(np.min(paths,axis=0)>2*EPS),weakest=min(pairs,key=lambda p:p["low"]),
                overlap=[p for p in pairs if p["high"]<=2*EPS],
                uncertain=[p for p in pairs if p["low"]<=2*EPS<p["high"]])


def prior(c,t):
    # At the start of shot two the entire late calibration record is available.
    before = np.broadcast_to(c[0][16:].reshape(1,-1),(49,66))
    return np.column_stack((t[0],before)),max(c[1],t[1])


def summarize_angles(track,err):
    return dict(maximum=float(track.max()),at_end=float(track[-1]),allowance=err,
                eighth=crossing(track,np.pi/8,err,0),quarter=crossing(track,np.pi/2,err,0))


def assemble(rows,flags):
    readings,angles,tracks = {},{},{}
    for name in sorted({part.rsplit("_",1)[0] for part in rows}):
        if name.startswith("fixed_"):
            continue
        methods = list(rotor.METHODS if name.startswith("reuse_256_") else rotor.aperture.METHODS)
        source = [rows[name+"_"+m] for m in methods]
        for tag in source[0]:
            key = name+"/"+tag
            pieces = [r[tag] for r in source]
            signals = np.array([s["samples"] for s in pieces])
            z = signals[:,:,:2]
            err = float(4*abs(z[1:]-z[0]).max()+1e-10)
            readings[key] = z[0],err
            drift = signals[:,:,3]
            if tag!="first":
                start = np.array([s["first"]["samples"] for s in source])[:,:,3]
                coast = np.array([s["coast"] for s in pieces])
                drift = np.column_stack((start,coast[:,1:],drift[:,1:]))
            e = float(4*abs(drift[1:]-drift[0]).max()+1e-10)
            angles[key] = summarize_angles(drift[0],e)
            tracks[key] = drift[0],e
    return readings,angles,tracks


def controls(rows,archive,flags):
    checks = {}
    def sample(name):
        return np.array(rows[name]["first"]["samples"])
    for j in range(1,16):
        if j==8:
            continue
        key = f"fixed_256_{j}_fine"
        checks[key] = float(abs(sample(key)[:,:3]-np.array(archive["traces"][f"ref_{16-j}"])).max())
    for j in (4,12):
        for m in rotor.aperture.METHODS:
            base = sample(f"reuse_1_{j}_{m}")[:,:4]
            checks[f"shift_{j}_{m}"] = float(abs(base-sample(f"angle_256_{16-j}_{m}")[:,:4]).max())
            checks[f"right_angle_{j}_{m}"] = float(abs(sample(f"angle_128_{j}_{m}")[:,:4]-
                                                       sample(f"angle_-128_{16-j}_{m}")[:,:4]).max())
            checks[f"null_{j}_{m}"] = float(abs(sample(f"null_16_{j}_{m}")[:,3]).max())
    flags.extend(k for k,v in checks.items() if v>1e-8)
    return checks


def misalignment(readings,flags):
    def get(a,j):
        return readings[(f"angle_{a}_{j}" if a else f"reuse_1_{j}")+"/first"]
    offsets,table = [0],{}
    for a in rotor.OFFSETS:
        if a:
            offsets.extend([-a,a])
        pos = [get(k,4) for k in offsets]
        neg = [get(k,12) for k in offsets]
        blind = compare(pos,neg)
        common = compare([prior(c,c) for c in pos],[prior(c,t) for c,t in zip(pos,neg)])
        known = [compare([p],[n]) for p,n in zip(pos,neg)]
        table[str(a)] = dict(offsets=offsets.copy(),uncalibrated=blind,shared=common,
                             fixed_offset={str(k):v for k,v in zip(offsets,known)})
        if a<=64 and blind["first"] is None:
            flags.append("angular tolerance "+str(a))
        if a==128 and not blind["overlap"]:
            flags.append("half-turn ambiguity")
    for j in (1,7):
        pair = compare([readings[f"edge_0_{j}/first"]],[readings[f"edge_0_{16-j}/first"]])
        table["edge_"+str(j)] = pair
        if pair["first"] is None:
            flags.append("edge "+str(j))
    return table


def memory(readings,tracks,flags):
    table = {}
    for b in rotor.INVERSE:
        names = [f"reuse_{b}_{j}/" for j in (4,12)]
        start = [readings[n+"first"] for n in names]
        initial = compare(start[:1],start[1:])
        before = initial["first"]
        if before is None:
            held = "no first decision"
        else:
            hi,lo = [],[]
            for n in names:
                track,err = tracks[n+"first"]
                peak = float(track[:int(8*before)+1].max())
                hi.append(peak+err)
                lo.append(peak-err)
            held = "yes" if max(hi)<=np.pi/8 else ("no" if max(lo)>np.pi/8 else "unresolved")
        if b==1 and held!="yes":
            flags.append("early alignment")
        item = dict(initial=initial,held=held)
        for gap in (0,24):
            choices,distances = {},{}
            radii = [EPS+c[1] for c in start]
            for label in ("plus","minus"):
                tests = [readings[n+str(gap)+"_"+label] for n in names]
                choices[label] = [prior(c,t) for c,t in zip(start,tests)]
                radii.extend(EPS+t[1] for t in tests)
                bounds = []
                for (cal,ec),(test,et) in zip(start,tests):
                    d = float(abs(cal[16:]-test[16:]).max())
                    u = 2*EPS+ec+et
                    bounds.append([max(0.,d-u),d+u])
                distances[label] = bounds
            same = max(x[1] for x in distances["plus"])
            other = min(x[0] for x in distances["minus"])
            threshold = 2*max(radii)
            records = compare(choices["plus"],choices["minus"])
            item[str(gap)] = dict(records=records,distances=distances,
                                  threshold=threshold,margin=other-same,
                                  exists=bool(same<other),preset=bool(same<=threshold<other))
            if b==1 and records["first"] is None:
                flags.append("reuse "+str(gap))
        table[str(b)] = item
    return table


def assess(rows,archive):
    flags,blocked,dark,lost = [],{},{},[]
    for name,pieces in rows.items():
        for tag,r in pieces.items():
            key = name+"/"+tag
            if "lost" in r:
                lost.append(key)
            elif name.endswith("_fine"):
                if r["blocked"]:
                    blocked[key] = r["blocked"]
                if r["dark"]:
                    dark.append(key)
    flags.extend(blocked)
    result = dict(flags=flags,blocked=blocked,invalid_clocks=dark,lost=lost)
    if lost:
        flags.extend(lost)
        return result
    readings,angles,tracks = assemble(rows,flags)
    result.update(control=controls(rows,archive,flags),angles=angles,
                  allowances={k:v[1] for k,v in readings.items()},
                  alignment=misalignment(readings,flags),reuse=memory(readings,tracks,flags))
    return result


def reduce_trials():
    packets,inputs = parents("observability-rotor-run")
    sources = rotor.sources()
    rows = {}
    for params,files in packets:
        key = params["part"]
        obj = files["reading.json"]
        if "lost" in obj:
            rows[key] = {"first":obj}
            continue
        if obj["sources"]!=sources or key!=obj["part"]:
            raise ValueError("Reference inputs changed: "+key)
        rows[key] = obj["rows"]
    if set(rows)!=set(rotor.grid()):
        raise ValueError("Incomplete orientation study")
    archive = json.loads((rotor.AREA/"selective_results.json").read_bytes())
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+m for m in ("rotor","reference","selective","local")])
    tests = unittest.TextTestRunner(verbosity=2).run(suite)
    result = assess(rows,archive)
    if not tests.wasSuccessful():
        result["flags"].append("tests")
    evidence("summary",dict(**result,inputs=inputs,sources=sources,tests=tests.testsRun,
                             failures=[str(v[0]) for v in tests.errors+tests.failures],rows=rows))
    verdict("gap" if result["flags"] else "diagnostic")
