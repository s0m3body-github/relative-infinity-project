"""Queue independent controls and reduce only complete sets of signed predictions."""
from itertools import product
import sys
import numpy as np
from rip_queue.science import evidence, verdict
from rip_queue.parallel_reductions import parents
from . import contacts, memory, receiver, records

GRIDS = {
    "contact": dict(bits=("0","3","4","6","8","12","16","24")),
    "storage": dict(drive=("wL","woL"), pulse=("wP","woP"), axes=("XY","Z"),
                    shared=("0","0.5","1"), steps=("41","81","161")),
    "route": dict(alpha=("-1","-0.25","-0.01","0","0.01","0.05","0.25","1"),
                  seed=tuple(map(str,range(8)))),
    "archive": dict(protocol=("delft",)),
}


def trial(kind, *args):
    if kind=="contact":
        bits = int(args[0])
        return dict(sequential=contacts.sequential(bits),
                    swap=contacts.reassignment(bits))
    if kind=="storage":
        drive, pulse, axes, shared, steps = args
        return memory.audit(drive,pulse,axes,float(shared),int(steps))
    if kind=="archive":
        return receiver.comparison()
    if kind!="route":
        raise KeyError(kind)
    alpha, seed = float(args[0]), int(args[1])
    v,gain = receiver.model()
    strength = float(np.mean(v*gain))
    return dict(exact=receiver.joint_record(strength,alpha),
                masked=receiver.relay("masked","spent",seed,alpha=alpha),
                readable=receiver.relay("readable","retained",seed,fraction=abs(alpha)),
                renewed=receiver.relay("masked","renewed",seed,alpha=0.))


def store(kind, *args):
    if len(args)!=len(GRIDS[kind]):
        raise ValueError(args)
    config = dict(zip(GRIDS[kind],args))
    evidence("trial",dict(archive=records.inputs(), kind=kind, config=config,
                          result=trial(kind,*args)))
    verdict("diagnostic")


def collect():
    packets, hashes = parents(tuple("transfer-"+k for k in GRIDS))
    data = {k:{} for k in GRIDS}
    manifest = records.inputs()
    for params, files in packets:
        packet = files["trial.json"]
        kind = packet["kind"]
        if packet["config"]!=params or packet["archive"]!=manifest:
            raise ValueError("archive or recipe mismatch")
        key = tuple(params[k] for k in GRIDS[kind])
        data[kind][key] = packet["result"]
    for k, grid in GRIDS.items():
        if set(data[k])!=set(product(*grid.values())):
            raise ValueError("incomplete "+k)
    return data, hashes


def assess(data):
    flags = []
    seq = data["contact"][("0",)]
    convergence = {}
    for (bits,), result in sorted(data["contact"].items()):
        worst = max(abs(row["predictions"]["overlap"][which]["predicted"] -
                        row["predictions"]["matrix"][which]["predicted"])
                    for row in result["sequential"].values() for which in ("first","second"))
        swap = result["swap"]
        drift = max(abs(swap["records"][k]["delta"]-swap["reference"][k]["delta"])
                    for k in ("bell","separable"))
        convergence[bits] = dict(sequential=worst,swap=drift)
        if bits in ("0","24") and max(worst,drift)>1e-6:
            flags.append("contact "+bits)
    retained = {}
    for (drive,pulse,axes,shared,steps), result in sorted(data["storage"].items()):
        if steps!="161":
            continue
        key = "/".join((drive,pulse,axes,shared))
        row = {}
        for law, report in result["reports"].items():
            shifts = {}
            for grid in ("41","81"):
                older = data["storage"][(drive,pulse,axes,shared,grid)]["reports"][law]
                shifts[grid] = dict(drift=max(abs(a-b) for a,b in zip(report["fitted"],older["fitted"])),
                                    outside=older["outside_with_calibration"])
            row[law] = dict(shifts=shifts, held_rms=report["held_rms"],
                            outside=report["outside_with_calibration"],
                            last_delta=report["readings"][-1]["delta"],
                            params=report["params"])
        retained[key] = row
    paths = {}
    for alpha in GRIDS["route"]["alpha"]:
        samples = [data["route"][(alpha,s)] for s in GRIDS["route"]["seed"]]
        group = dict(exact=samples[0]["exact"])
        for case in ("masked","readable","renewed"):
            rows = [sample[case] for sample in samples]
            expected = rows[0]["expected"]
            estimates = {}
            for name, target in expected.items():
                values = np.array([x["observed"][name] for x in rows])
                mean = float(values.mean())
                se = float(values.std(ddof=1)/np.sqrt(len(values)))
                estimates[name] = dict(mean=mean, se=se, target=target)
                if abs(mean-target)>6/np.sqrt(sum(x["count"] for x in rows)):
                    flags.append("/".join((alpha,case,name)))
            group[case] = estimates
        paths[alpha] = group
    return dict(contacts=seq, convergence=convergence, storage=retained,
                receiver=data["archive"][("delft",)], paths=paths, numerical_flags=flags)


def main():
    if sys.argv[1]=="review":
        data, hashes = collect()
        evidence("comparison",dict(inputs=hashes,archive=records.inputs(),**assess(data)))
        verdict("diagnostic")
    else:
        store(*sys.argv[1:])


if __name__=="__main__":
    main()
