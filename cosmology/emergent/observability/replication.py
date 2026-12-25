"""The independently authored replica never receives the comparison traces."""
import json
import sys
import unittest
import itertools
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import replica, aperture, rotor

E = 24.
SIZES = (64,96)


def sources():
    files = ("replica.py","replica-question.md","test_replication.py","replication.py",
             "sequence-forecast.md","public_sequence_push.json")
    return {f:sha(rotor.AREA/f) for f in files}


def after(prepared,phi,ell):
    _,_,psi,m,y,p = prepared
    return phi,ell,psi+6*m,m,y+6*p/E,p


def exchange(before,after,n):
    # Compare mechanical energies site by site at the two free boundaries.
    def energy(x):
        return .5*(x[1]**2+x[3]**2+x[5]**2/E)
    def momentum(x):
        k = 2j*np.pi*np.fft.fftfreq(48*n,1/n)
        return -sum(float(np.dot(q,np.fft.ifft(k*np.fft.fft(p)).real))
                    for p,q in zip(x[::2],x[1::2]))/n
    return dict(energy=float(abs(energy(after)-energy(before)).max()),
                angular=float(abs(after[1]+after[3]-before[1]-before[3]).max()),
                translation=momentum(after)-momentum(before),
                work=float(np.sum(before[5]**2-after[5]**2)/(2*E*n)))


def trial(part):
    head = part.split("_")
    n = int(head[0])
    if len(head)==1:
        trace,phi,ell = replica.shot(n,1)
        return dict(part=part,trace=trace.tolist(),phi=phi.tolist(),ell=ell.tolist(),sources=sources())
    _,a,d,first = head
    packets,ids = parents("observability-replication-start")
    start = {p["part"]:f["reading.json"] for p,f in packets}[str(n)]
    if "lost" in start or start["sources"]!=sources():
        raise ValueError("calibration unavailable")
    phi = np.array(start["phi"])+(np.pi/2 if a=="a" else -np.pi/2)
    phi += np.pi/192 if d=="i" else -np.pi/192
    z = np.zeros_like(phi)
    state = (phi,np.array(start["ell"]),z,z,z,z+E)
    traces,events = {},{}
    def follow(held,prefix):
        i = len(prefix)
        ready,slack = replica.station(n,i,E,held)
        lead = float((78.25*i-held[4]).min())
        end = float((78.25*(i+1)-ready[4]-6*ready[5]/E).min()) if i<2 else None
        late = slack<0 or lead< -1e-10 or (i<2 and end<0)
        events[prefix or "start"] = dict(**exchange(held,ready,n),slack=slack,lead=lead,end=end,
                                          late=bool(late),min_p=float(ready[-1].min()))
        if late:
            return
        for sign in first if not i else "pn":
            trace,phi,ell = replica.shot(n,1 if sign=="p" else -1,*ready[:2])
            traces[prefix+sign] = trace.tolist()
            if i<2:
                follow(after(ready,phi,ell),prefix+sign)
    follow(state,"")
    return dict(part=part,inputs=ids,sources=sources(),traces=traces,events=events,
                calibration=start["trace"],invalid=len(traces)!=7)


def reduce_trials():
    from . import sequence, transfer
    packets,ids = parents("observability-replication-run")
    inputs = sources()
    table,lost,flags = {},{},[]
    for p,f in packets:
        key,row = p["part"],f["reading.json"]
        if "lost" in row:
            lost[key] = row["lost"]
            continue
        assert key==row["part"] and row.pop("sources")==inputs
        table[key] = row
    assert set(table)|set(lost)=={"_".join(v) for v in itertools.product(("64","96"),"ab","id","pn")}
    old = json.loads((rotor.AREA/"sequence_results.json").read_bytes())
    assert old["sources"]==sequence.sources()
    bank = transfer.bank()
    metrics,comparisons = {},{}
    for n in SIZES:
        offsets,calerr,events,mismatch,details = {},[],[],[],{}
        for key,z in table.items():
            size,a,d,s = key.split("_")
            if int(size)!=n:
                continue
            if z["invalid"]:
                flags.append("missing "+key)
            other = old["records"][f"{a}_{d}_0_{s}_fine"]
            calerr.append(float(abs(np.array(z["calibration"])-np.array(
                other["calibration"]["samples"])[:,:2]).max()))
            events.extend(z["events"].values())
            for path,signal in z["traces"].items():
                label = f"{a}_{d}_0_{path}"
                primary = np.array(other["rows"][path]["wave"]["samples"])[:,:2]
                measured = np.array(signal)
                diff = measured-primary
                j,k = np.unravel_index(abs(diff).argmax(),diff.shape)
                offsets[label] = float(abs(diff).max())
                call = transfer.decode(bank[len(path)],measured[16:])
                expected = old["uses"][str(len(path))]["details"][label]["apparent"][-1]
                if call["choice"]!=expected:
                    mismatch.append(label)
                details[label] = dict(t=int(j)/8,channel=int(k),signed=float(diff[j,k]),
                                      max=offsets[label],decision=call["choice"],primary=expected)
        if not events:
            flags.append("no events "+str(n))
            continue
        summary = dict(count=len(offsets),worst=max(offsets,key=offsets.get,default=None),
                       peak=max(offsets.values(),default=None),calibration=max(calerr),mismatch=mismatch,
                       slack=min(v["slack"] for v in events),late=sum(v["late"] for v in events),
                       residuals={k:max(abs(v[k]) for v in events)
                                  for k in ("angular","energy","translation")},details=details)
        if len(offsets)!=56 or mismatch or summary["late"]:
            flags.append("decisions or timing "+str(n))
        metrics[n] = summary
        comparisons[n] = offsets
    if lost:
        flags.append("lost")
    if len(metrics)==2 and all(v["count"]==56 for v in metrics.values()):
        for key,x in comparisons[96].items():
            low = comparisons[64][key]
            if x>=1.e-6 or (low>=1.e-8 and x>=low):
                flags.append("trace "+key)
        if metrics[96]["calibration"]>=1.e-6 or (metrics[64]["calibration"]>=1.e-8
                and metrics[96]["calibration"]>=metrics[64]["calibration"]):
            flags.append("calibration")
    tests = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("replication","sequence","transfer")]))
    if not tests.wasSuccessful():
        flags.append("tests")
    evidence("summary",dict(flags=flags,metrics=metrics,records=table,lost=lost,inputs=ids,
                             sources={**sequence.sources(),**inputs,
                                      "sequence_results.json":sha(rotor.AREA/"sequence_results.json")},
                             tests=tests.testsRun,failures=[str(v[0]) for v in tests.errors+tests.failures]))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    if len(sys.argv)>1:
        aperture.run_trial(trial)
    else:
        reduce_trials()
