"""Audit all point samples and report witnessed lower and upper information bounds."""
import numpy as np
from rip_queue.science import evidence,verdict
from ...shear.summarize import collect
from . import packet_memory as s, information as info

EPS = (.1,.5,1.,2.,5.,10.)


def scenarios(k):
    for n in (2,4,8,16,32):
        yield "shared"+str(n),[(a,a) for a in range(0,32,32//n)]
    if k!=2:
        for n in (2,4,8):
            yield "independent"+str(n),[(a,b) for a in range(0,32,32//n) for b in range(0,32,32//n)]


def assess(grid,law,k):
    groups = {}
    for family,phases in scenarios(k):
        values = np.array([[mesh[p]["values"] for p in phases] for mesh in grid])
        fine = values[-1]
        loss = .5*np.ptp(fine,axis=0)
        data = dict(phases=phases,single_label_radii=loss.tolist(),summary={})
        if law=="linear" and family=="shared32":
            data["linear_continuum"] = {str(t):[info.harmonic(fine[:,i,1],e) for e in EPS]
                                        for i,t in enumerate(s.TIMES)}
        for j,t in enumerate(s.TIMES):
            if t==1:
                continue
            reports = {}
            views = dict(central=values[:,:,j,1:2])
            if family in ("shared32","independent8") or t==s.TIMES[-1]:
                views.update(central_history=values[:,:,:j+1,1],
                             three_history=values[:,:,:j+1,1:].reshape(3,len(phases),-1))
            for key,view in views.items():
                target = view[-1]
                delta = float(np.max(abs(target-view[1])))
                trials = [info.cover(target,e) for e in EPS]
                one = trials[EPS.index(1.)]
                reports[key] = dict(classes=[r["classes"] for r in trials],
                    bits=[r["bits"] for r in trials],one_pp=one,
                    one_pp_grids=[info.cover(y,1.)["bits"] for y in view[:2]]+[one["bits"]],
                    step_pp=delta,step_sensitivity=info.cover(target,1.,delta)["bits"])
            data["summary"][str(t)] = reports
        groups[family] = data
    return groups


def evaluate():
    source = s.archive()
    rows,hashes = collect("recurring-memory-run",s.GRID,
        lambda r:r["inputs"]==source and tuple(r["times"])==s.TIMES)
    groups,flags = {},[]
    for k in (2,3,5):
        for law in s.GRID["law"]:
            label = str(k)+"/"+law
            grid = []
            diagnostics = []
            for n in s.GRID["resolution"]:
                table = {}
                for i,(count,states) in enumerate(s.BLOCKS):
                    if count!=k:
                        continue
                    record = rows[str(i),law,n]
                    if record["count"]!=k or [tuple(r["phases"]) for r in record["states"]]!=states:
                        raise ArithmeticError("changed preparation")
                    for a in record["states"]:
                        table[tuple(a["phases"])] = a
                if len(table)!=(32 if k==2 else 88):
                    raise ArithmeticError("missing phases")
                ref = table[0,0]["initial"]
                match = max(abs(r["initial"][name]-v) for r in table.values() for name,v in ref.items())
                err = {name:max(abs(r["final"][name]-r["initial"][name]) for r in table.values())
                       for name in ref}
                edge = max(r["edge"] for r in table.values())
                recorded = np.array([a["values"] for a in table.values()])
                premature = float(np.ptp(recorded[:,:3],axis=0).max())
                total = float(np.max(abs(recorded[:,:,0]-100.)))
                if match>1.e-9 or premature>1.e-8 or edge>1.e-9 or total>1.e-6 or err["P"]>1.e-6 or err["E"]>.001:
                    flags.append([label,n,"conservation, preparation or pre-contact"])
                diagnostics.append(dict(initial=ref,match=match,early= premature,edge=edge,
                                      change=err,total_pp=total))
                grid.append(table)
            result = assess(grid,law,k)
            if law=="linear" and any(v[0]["residual"]>1.e-7 for v in
                                      result["shared32"]["linear_continuum"].values()):
                flags.append([label,"linear superposition"])
            groups[label] = dict(diagnostics=diagnostics,results=result,
                table=[dict(phases=p,values=r["values"]) for p,r in sorted(grid[-1].items())])
    return dict(inputs=hashes,archive=source,times=s.TIMES,epsilon=EPS,flags=flags,groups=groups)


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
