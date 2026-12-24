"""Cross the zero-speed inertia, two gravity assignments, and three measured comparisons."""
from itertools import product
from rip_queue.science import evidence,verdict
from ...shear.summarize import collect
from . import fall as f


def evaluate():
    archive = f.archive()
    rows,hashes = collect("recurring-fall-run",f.GRID,lambda r:r["inputs"]==archive and r["duration"]==44)
    out,flags,inside = {},[],[]
    for law,a,response in product(f.m.D,f.m.ANGLES,f.GRID["response"]):
        label = "/".join((law,a,response))
        data = {k:[rows[law,a,response,k,n] for n in f.m.MESH] for k in f.LOADS}
        all_rows = [v[-1] for v in data.values()]
        anchor = f.transfer(float(a),f.m.fraction(law),response)
        predicted = anchor["Rb87"]["ratio"]
        def paired(k,j,field):
            return [(u[field]+v[field])/2 for u,v in zip(data[k],data[j],strict=True)]
        pairs = {}
        for field in ("accel","late","transported"):
            large = paired("plus","minus",field)
            small = paired("shallow","opposite",field)
            pairs[field] = dict(large=large,small=small,prediction=predicted,
                minus_limit=small[-1]-predicted,step=small[-1]-small[-2],
                asymmetry=data["shallow"][-1][field]-data["opposite"][-1][field])
        rates = {k:[v["rate"]-v["expected"] for v in data[k]] for k in ("up","down")}
        force = max(abs(v["force_error"]) for v in all_rows)
        q = max(v["charge"] for v in all_rows)
        for tag,test in (("norm",q<1.e-8),("edge",max(v["edge"] for v in all_rows)<1.e-8),
                         ("uniform rate",max(abs(z[-1]) for z in rates.values())<.001),
                         ("momentum",force<.0002),("mesh",abs(pairs["accel"]["step"])<.003),
                         ("reversal",abs(pairs["accel"]["asymmetry"])<1.e-6)):
            if not test:
                flags.append([label,tag])
        passed = anchor["fall"]["inside"] and all(z["inside"] for z in anchor["clocks"].values())
        if passed:
            inside.append(label)
        out[label] = dict(conditional=anchor,acceleration=pairs,clock_residual=rates,
                max_energy_error=max(v["energy"] for v in all_rows),force_error=force,
                charge_error=q,gradient=data["shallow"][-1])
    return dict(inputs=hashes,archive=archive,groups=out,conditional_passes=inside,flags=flags)


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
