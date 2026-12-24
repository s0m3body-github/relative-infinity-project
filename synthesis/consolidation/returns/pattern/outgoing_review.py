"""Cross the trajectory, independent initial spectrum and t=200 reproduction."""
from rip_queue.science import evidence,verdict
from rip_queue.study_inputs import load
from .review import read
from . import outgoing as o, moving_zeros as z


def project(track):
    # Forecast the last position and width before using the t=800 measurement.
    _,a,b,c = track["history"][-1]
    result = dict(issues=track["issues"],spreading=track.get("spreading"),supported=False)
    if a is None or b is None or c is None or c[1]<=0.:
        return result
    offset = c[0]-(2*b[0]-a[0])
    width = c[1]-(2*b[1]-a[1])
    v = (b[0]-a[0])/200.
    r = track["final"]
    p = r["small"]
    m = (p["E"]**2-p["P"]**2)**.5 if p["E"]>abs(p["P"]) else None
    diff = None if m is None or r["mass"] is None else m-r["mass"]
    result.update(forecast_velocity=v,offset=offset,width_error=width,mass_step=diff,
                  support=[a[2],b[2],c[2]],last_speed=r.get("velocity"),last_rate=r.get("rest_rate"))
    result["supported"] = (not track["issues"] and abs(offset)<.5*c[1] and abs(width)<.2*c[1]
                           and diff is not None and abs(diff)<.12*r["mass"])
    return result


def compare_spectrum(mode,group):
    # Associate by sign only. Do not select the best fitting spectral root.
    results = {}
    for side in o.TRACKS:
        def corresponding(v):
            return abs(v)<=.01 if side=="centre" else v>.01 if side=="right" else v<-.01
        roots = [r for r in mode["roots"] if corresponding(r["velocity"])]
        track = group["tracks"][side]
        t = track["final"]
        delta = None
        if len(roots)==1 and t is not None and "rest_rate" in t and t["mass"] is not None:
            r = roots[0]
            delta = dict(speed=t["velocity"]-r["velocity"],mass=t["mass"]-r["mass"],
                         intensity=t["large"]["Q"]-r["Q"],rate=t["rest_rate"]-r["frequency"])
        results[side] = dict(roots=roots,difference=delta,track_flags=track["issues"])
    return results


def evaluate():
    plan = read("outgoing-jobs")
    expected = {r["id"]:r for r in plan["controls"]}
    for s in plan["studies"]:
        expected[s["score"]] = dict(recipe=s["recipe"],revision=s["revision"],parameters=s["parameters"],
            count=s["total"]-1,after=s["inputs"])
    packets, hashes = load(expected)
    controls = [packets[r["id"]] for r in plan["controls"]]
    if [v["checks.json"]["tests"] for v in controls[:3]]!=[4,4,2]:
        raise ArithmeticError("lost a calibration")
    bench = controls[-1]["summary.json"]
    if bench!=read("bump"):
        raise ValueError("unmatched benchmark")
    scores = [packets[r["score"]]["summary.json"] for r in plan["studies"]]
    spectrum = scores[-1]
    if spectrum["archive"]!=z.archive():
        raise ValueError("unmatched initial spectrum")
    data,bands,transitions,poles,comparison = {},{},{},{},{}
    for summary in scores[:-1]:
        if summary["archive"]!=o.archive():
            raise ValueError("changed transport")
        sep = summary["separation"]
        for law in o.LAWS:
            key = sep+"/"+law
            line = []
            for j in range(32):
                tag = law+"/"+str(j)
                name = key+"/"+str(j)
                r = summary["groups"][tag]
                tracks = {side:project(t) for side,t in r["tracks"].items()}
                keep = [side for side in r["candidates"] if tracks[side]["supported"]]
                data[name] = dict(original=r["candidates"],persistent=keep,tracks=tracks,
                                  central=r["central"],issues=r["issues"])
                line.append(keep)
                if sep=="12" and tag in bench["cases"]:
                    comparison[tag] = 100*r["central"][0]-bench["cases"][tag]["percent"]
                if law=="0":
                    k = sep+"/"+str(j)
                    poles[k] = dict(unresolved=k in spectrum["flags"],
                                    comparison=compare_spectrum(spectrum["groups"][k],r))
            bands[key] = line
            transitions[key] = [[i,(i+1)%32] for i,r in enumerate(line) if r!=line[(i+1)%32]]
    return dict(inputs=hashes,groups=data,by_phase=bands,changes=transitions,
        spectral=poles,benchmark_change=compared(comparison),permanent_stability=False)


def compared(values):
    if len(values)!=6:
        raise ArithmeticError("lost benchmark point")
    return values


if __name__=="__main__":
    evidence("comparison",evaluate())
    verdict("diagnostic")
