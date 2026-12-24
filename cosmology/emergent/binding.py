"""Independently perturb conserved charge to predict the response to a background."""
import json
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import dressed as d, universal as u, carrier as c

NAME = "recurring-cosmos-binding-run"
RECIPE = u.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {**d.SOURCES, "binding_grid":sha(RECIPE),
           **{k:sha(u.HERE/k) for k in ("binding.md","binding.py","test_binding.py","dressed_results.json")}}
OLD = json.loads((u.HERE/"dressed_results.json").read_bytes())
STEP = .004


def variations(shape):
    return ["base"]+[k+t for k in "ab"[:len(d.SHAPES[shape])] for t in "PMpm"]


def trial(key):
    shape,law,level,L,change = key.split("_")
    charges = list(d.SHAPES[shape])
    if change!="base":
        axis,sign = change
        dq = STEP*(1 if sign.isupper() else .5)*(1 if sign.lower()=="p" else -1)
        charges["ab".index(axis)] += dq/4
    eta,load,length = u.ETAS[law],float(level),int(L)
    s,w,err = d.prepare(charges,eta,load,length,96)
    h = s.phi
    v,z = s.z[:,0],s.z[:,1]
    B = np.sum(2*(v.conj()*z).real,axis=0)
    U = np.sum(abs(v*z)**2,axis=0)
    rho = np.sum(abs(s.z[:len(w)])**2,axis=1)
    grad = (c.SPEED*c.motion.derivative(h,1/s.n))**2/(2*s.kappa)
    potential = (c.OMEGA*h)**2/(2*s.kappa)
    stress = np.sum(w[:,None]*rho,axis=0)-(1+h)*B+(1+eta*h)*U+grad-potential
    G = float(grad.sum()/s.n)
    boundary = float(length*stress[0])
    interaction = float(eta*((1+h)*U).sum()/s.n)
    diff = 2*G-boundary-interaction
    energy = sum(d.background(s,0.))
    source = float(d.source(s).sum()/s.n)
    result = dict(omega=w.tolist(),E=energy,gradient=G,boundary=boundary,interaction=interaction,
                  D=diff,closure=source-energy-diff,charge=d.initial_error(s,charges),
                  stress_error=float(np.ptp(stress)),residual=err)
    if change=="base":
        past = OLD["rows"].get("_".join((shape,law,level,L,"fine","static")))
        if past is None:
            past = d.static(charges,eta,load,length,.001,1.e-9)
        result["measured"] = dict(weight=past["weight"],clock=past["clock"])
    return result


def branch(rows):
    base = rows["base"]
    def slopes(k,a):
        big = (rows[a+"P"][k]-rows[a+"M"][k])/(2*STEP)
        small = (rows[a+"p"][k]-rows[a+"m"][k])/STEP
        return [big,small,(4*small-big)/3]
    checks,frequencies,shifts,raw = [],[],[],[]
    for a,w in zip("ab",base["omega"]):
        energy = slopes("E",a)
        diff = slopes("D",a)
        checks.append(energy[-1]-w)
        frequencies.append(1+diff[-1]/w)
        shifts.append((diff[1]-diff[0])/w)
        raw.append(dict(energy=energy,binding=diff))
    pred = 1+base["D"]/base["E"]
    return dict(weight=pred,weight_difference=pred-base["measured"]["weight"],
                clock=frequencies,clock_difference=[x-y for x,y in zip(frequencies,base["measured"]["clock"])],
                energy_check=checks,clock_step=shifts,derivatives=raw,
                pieces=[p/base["E"] for p in (2*base["gradient"],-base["boundary"],-base["interaction"])])


def summary():
    if OLD["sources"]!=d.SOURCES or OLD["flags"]:
        raise ValueError("unmatched stationary comparison")
    jobs,inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    data = {k:jobs[k,]["row"] for k in GRID["part"]}
    flags,branches,contrasts = [],{},{}
    for key,row in data.items():
        if ("lost" in row or row["charge"]>1.e-6 or abs(row["closure"])>1.e-6
                or row["stress_error"]>1.e-6):
            flags.append(key)
        prefix,change = key.rsplit("_",1)
        if change!="base":
            continue
        shape,tag = prefix.split("_",1)
        records = {k:data[prefix+"_"+k] for k in variations(shape)}
        if any("lost" in v for v in records.values()):
            continue
        b = branch(records)
        if max(map(abs,b["energy_check"]))>1.e-5:
            flags.append(prefix+" derivative")
        branches.setdefault(tag,{})[shape] = b
    for tag,b in branches.items():
        if len(b)!=3:
            continue
        p,q,r = (b[s] for s in ("first","second","both"))
        def differences(func):
            return dict(weight=func(p,"weight")-func(q,"weight"),
                independent=func(q,"clock")[0]-func(p,"clock")[0],
                colocated=func(r,"clock")[1]-func(r,"clock")[0])
        pred = differences(lambda x,k:x[k])
        errors = differences(lambda x,k:x[k+"_difference"])
        movement = OLD["contrasts"].get(tag+"_weak")
        contrasts[tag] = dict(prediction=pred,difference=errors,
            components=[a-b for a,b in zip(p["pieces"],q["pieces"])],
            fine=OLD["static"].get(tag+"_fine"),coarse=OLD["static"].get(tag+"_coarse"),
            dynamic=None if movement is None else dict(
                difference=pred["weight"]-movement["96"]["combined"],
                grid=movement["change"]["combined"]))
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_binding"))
    if not tests.wasSuccessful():
        flags.append("tests")
    return dict(tests=tests.testsRun,flags=flags,sources=SOURCES,inputs=inputs,rows=data,
                branches=branches,contrasts=contrasts)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        try:
            row = trial(key)
        except ArithmeticError as exc:
            row = dict(lost=str(exc))
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=row))
        verdict("diagnostic")
    else:
        results = summary()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
