"""Compile the six retrofitted devices and compare recovery, held-out hardware and costs."""
import numpy as np
from . import return_path as rp, fit, score, price, bench, clock
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = fit.HERE
CHIPS = ["joint-1","joint-2","count-1-0","count-2-0","count-1-16","count-2-16"]
PARTS = (["tests","price-1","price-2"]+[p+"-"+c for c in CHIPS for p in ("old","new","return")])
FILES = [*(D/t for t in ("return-protocol.md","transfer.md","extension.md","fit.py","design.json",
                           "targets.json","targets.py","fits.json","test_return.py","price.py","score.py",
                           "manufacture.py","pointer.py","clock.py","recovery.py","return_path.py","bench.py")),
         *(D.parent/t for t in ("five.py","transfer.py","certificate.py","counting.py","propagation.json")),
         "rip_queue/recipes/pointer-return-run.json","rip_queue/recipes/pointer-return-score.json",
         "rip_queue/studies/pointer-return.json"]


def program(key):
    typ,r,*a = key.split("-")
    side = int(r)
    chip = rp.joint_chip(side) if typ=="joint" else rp.count_chip(side,-int(a[0]))
    if chip.arrival>=360 or np.abs(np.diff(chip.route,axis=0)).max()>1:
        raise ValueError("Unreachable record")
    return chip,side,typ=="joint"


def readings(key,midpoint):
    chip,r,joint = program(key)
    weight = clock.timing(chip,600,"keep")
    ticket = clock.outside(600,chip.arrival)
    labels = [i/2 for i in range(209,240,2)] if midpoint else range(104,121)
    errors,adverse,measured,flags = {},{},[],[]
    for k in labels:
        if joint:
            mass = rp.joint_out(chip,rp.p.prepare(k))
        else:
            row = rp.count_trial(chip,k,1.)
            mass = row["position"]
            errors[str(k)] = {tag:row[tag] for tag in
                              ("copy_error","kernel_error","norm","source","inverse","blank")}
            if max(row["copy_error"],row["kernel_error"],abs(row["blank"]-1))>1e-10:
                flags.append(f"counting {k}")
            if not midpoint:
                for gain in (0.,.999,1.001):
                    trial = rp.count_trial(chip,k,gain)
                    adverse.setdefault(str(gain),[]).append(
                        bench.windows(chip.stations,trial["position"],r))
        if abs(sum(mass)-1)>1e-10 or min(mass)<0:
            flags.append(f"normalization {k}")
        measured.append(bench.windows(chip.stations,np.array(mass)*weight,r))
    if midpoint:
        return dict(read=measured,flags=flags)
    goal = np.array([score.tables(g,r) for g in (60,90,120)])
    signed = np.array(measured)-goal
    high = np.max(abs(signed),axis=(1,2))
    if max(high[:2])>.01 or ticket>1e-8:
        flags.append("receiver")
    controls = {k:float(np.max(abs(np.array(y)-goal[:2]))) for k,y in adverse.items()}
    return dict(read=measured,maximum=high.tolist(),flags=flags,errors=errors,
                signed120=signed[2].tolist(),arrival=chip.arrival,outside=ticket,
                device=chip.audit,adverse=controls)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_return",__package__+".test_pointer")
    kind,key = part.split("-",1)
    if kind=="price":
        return price.check(rp.issued("joint-"+key))
    if kind=="return":
        chip,_,joint = program(key)
        q = rp.restoration(chip,joint)
        return dict(**q,flags=[])
    return readings(key,kind=="new")


def review(rows):
    checked = {}
    for name in CHIPS:
        result = fit.verify(rp.issued(name))
        old = rows["old-"+name]
        ret = rows["return-"+name]
        if abs(max(old["maximum"][:2])-result[1])>1e-9 or len(rows["new-"+name]["read"])!=16:
            raise ArithmeticError("Position certificate mismatch")
        checked[name] = [result[0],max(old["maximum"][:2]),old["maximum"][2],ret["inverse"],ret["best"]]
    return dict(tests=rows["tests"]["tests"],checked=checked,flags=[])


if __name__=="__main__":
    run("pointer-return",PARTS,FILES,evaluate,review)
