"""Cross the two frozen comparisons with the same storage law at every detector."""
import json
from pathlib import Path
import numpy as np
from rip_queue.study_inputs import load
from rip_queue.science import evidence,verdict
from . import batch,device,direction,exposure


def outcome_bound(success,mass):
    """Upper bound on a mean of conditional probabilities with shared mixture weights."""
    if np.any(mass<=0) or np.any(success<0) or np.any(success>mass):
        raise ValueError("invalid branch mass")
    rates = success/mass
    floor = rates.min(axis=0)
    remainder = np.maximum(0.,success-floor*mass)
    linear = floor + remainder/mass.min(axis=0)
    return float(min(rates.max(axis=0).mean(),linear.mean(axis=1).max()))


def limits(cell):
    out = {}
    for i,(name,(observed,width)) in enumerate(device.readings()["outcomes"].items()):
        n,d = cell[:,:,:,i,:].reshape(9,6,2).transpose(2,0,1)
        upper = outcome_bound(n,d)
        lower = 1-outcome_bound(d-n,d)
        out[name] = dict(minimum=lower,maximum=upper,cut=[observed-2*width,observed+2*width],
                         excluded=upper+1e-12<observed-2*width or lower-1e-12>observed+2*width)
    return out


def sensitivity(retained,axes,scans):
    transfer = {}
    for split in exposure.SPLITS:
        for pulse in exposure.PULSES:
            for axis in ("XY","X","Y"):
                label = "/".join([split,pulse,axis])
                trials = [v["models"] for k,v in retained["comparison"].items()
                          if k.startswith(label+"/")]
                if len(trials)!=6:
                    raise ValueError("missing covariance choice")
                def contrast(m,q):
                    return m["shuffle"]["errors"][q+"/XY"]-m["attempt"]["errors"][q+"/XY"]
                result = {}
                for q in exposure.PULSES:
                    delta = [contrast(m,q) for m in trials]
                    result[q] = dict(smaller=sum(v<0 for v in delta),range=[min(delta),max(delta)])
                transfer[label] = result
    calibrated = {}
    for source in device.LINKS:
        variants = {k:v for k,v in axes["comparison"].items() if k.startswith(source+"/")}
        calibrated[source] = dict(
            isotropic=sorted(k for k,v in variants.items() if not any(v["fixed"]["isotropic"]["misses"].values())),
            feasible={n:sorted(k for k,v in variants.items() if v["grid"][n]["ranges"][
                          "six/pooled/outcomes/unconditional"]["count"]) for n in ("30","60","120")})
    spreads = {}
    for source in ("aligned","optical"):
        models = {k.split("/")[1]:v["predictions"] for k,v in scans.items()
                  if k.startswith(source+"/") and k.endswith("/isotropic")}
        if set(models)!=set(exposure.LAWS):
            raise ValueError("missing joint transfer")
        for group,rows in models["attempt"].items():
            for name,obs in rows.items():
                z = {k:v[group][name]["widths"] for k,v in models.items()}
                spreads["/".join([source,group,name])] = dict(
                    all_widths=max(z.values())-min(z.values()),
                    shuffle_minus_attempt=z["shuffle"]-z["attempt"],
                    shuffle_minus_clock=z["shuffle"]-z["clock"])
    return dict(storage=transfer,receiver=calibrated,spread=spreads,
                largest={key:max(spreads,key=lambda k:abs(spreads[k][key]))
                         for key in next(iter(spreads.values()))})


def assess():
    plan = json.loads(Path(__file__).with_name("parents.json").read_text())
    packets,hashes = load(plan)
    def parent(name,key):
        row, = [v for k,v in packets.items() if plan[k]["recipe"]==name]
        return row[key+".json"]
    retained = parent("cost-reduce","panel")
    cost = parent("cost-recover","comparison")
    axes = parent("cost-direction-review","comparison")
    bound = parent("cost-bounds","bounds")
    if retained["archive"]!=batch.manifest() or cost["archive"]!=batch.manifest() or axes["archive"]!=direction.archive():
        raise ValueError("calibration mismatch")
    if retained["primary"]!="short/wP/XY/1/0" or axes["primary"]!="optical/average/accepted":
        raise ValueError("calibration changed")
    for source in ("aligned","optical"):
        batch.exposure_error(bound["rows"][source]["positive"]["pooled_X"],cost["phase_only"][source])
    x = np.arange(1,1000)
    primary = retained["data"]
    _,scale,power = primary["idle"]["wP/XY"]
    scans = {}
    envelopes = {}
    for source in ("aligned","optical"):
        baseline,_ = device.corners(source,"average","accepted")
        envelopes[source+"/original"] = limits(baseline)
        batch.exposure_error(device.report(baseline.mean(axis=(0,1))),
                             axes["controls"][source+"/average/accepted"]["isotropic"])
    for law,study in primary["laws"].items():
        s = np.exp(-exposure.loss(law,x,scale,power,study["f"]))
        np.testing.assert_allclose(s.mean(),study["survival"],rtol=0.,atol=1.e-12)
        for source in ("optical","aligned"):
            cell,meta = device.corners(source,"average","accepted",s)
            envelopes[source+"/"+law] = limits(cell)
            # Fixed directions are counterfactuals. No directions fitted to the receiver.
            for k,signal in [("isotropic",cell.mean(axis=(0,1))),
                             *[(a,cell[j,j]) for j,a in enumerate("XYZ")]]:
                report = device.report(signal)
                scans["/".join((source,law,k))] = dict(
                    predictions=report,summary=direction.summarize(report),
                    storage=study["groups"]["wP/XY"]["outside"],
                    unprotected=study["groups"]["woP/XY"]["outside"])
    diagnostics = {}
    for k,item in packets.items():
        name = plan[k]["recipe"]
        if name=="measurement-replay":
            r = item["measurements.json"]
            diagnostics["cases-"+r["preparation"]] = {q:r[q] for q in ("scores","cases","observations")}
        if name=="parity-register":
            r = item["parity.json"]
            diagnostics["register-"+r["preparation"]] = {q:r[q] for q in ("outcomes","reference_passing")}
    return dict(inputs=hashes,retention=cost["retention"],direction=axes["comparison"][axes["primary"]],
                sensitivity=sensitivity(retained,axes,scans),envelopes=envelopes,equivalence=cost["equivalence"],
                cadence=cost["duration"],probe=cost["workload"],simulation_flags=cost["simulation_flags"],
                joint=scans,regression=parent("simulator-tests","simulator-tests"),controls=diagnostics)


if __name__=="__main__":
    evidence("comparison",assess())
    verdict("diagnostic")
