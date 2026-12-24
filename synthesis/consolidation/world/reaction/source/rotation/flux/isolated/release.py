"""Motion and angular impulse at fixed and box-dependent mechanical calibration."""
import json
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import pulse as p,study
from .. import response as s

HERE = study.HERE
RECIPE = HERE.parents[7]/"rip_queue/recipes/world-isolated-release-run.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("motion.md","static.json","pulse.py","test_pulse.py","pulse_check.py",
         "pulse_tests.json","release.py")
SOURCES = {**study.SOURCES,**{k:sha(HERE/k) for k in FILES},"motion_recipe":sha(RECIPE)}
STATIC = json.loads((HERE/"static.json").read_bytes())
TESTS = json.loads((HERE/"pulse_tests.json").read_bytes())
RULES = s.NAMES
COLUMNS = [f"{rule}_{k}" for rule in RULES for k in ("peak","end")]+[
            "adjusted_four_source_end","static_end","mechanical_peak","mechanical_end"]
TOL = 1.e-10
peak = s.r.peak


def signed(x):
    return float(x[np.argmax(abs(x))])


def readings(result):
    q,v,acc,curves = result
    angular = s.t.cross(q,v)/s.t.OMEGA
    out = []
    for i in range(len(s.r.LAUNCH)):
        row = []
        for x in curves[:,:,i,3]:
            row.extend([signed(x),float(x[-1])])
        row.extend([*curves[-1,-1,i,:2].tolist(),signed(angular[:,i]),float(angular[-1,i])])
        out.append(row)
    return out


def difference(left,right):
    x,v,_,c = left
    y,u,_,d = right
    return [peak(x-y),peak(s.t.cross(x,v)-s.t.cross(y,u))/s.t.OMEGA,peak(c[...,3]-d[...,3])]


def run(key):
    site,wid,shape,pl,step = key.split("-")
    n,w = int(site),int(wid)
    label = "-".join((site,wid,shape,pl))
    sides = sorted(map(int,STATIC["rows"][label+"-axis"]))
    r = p.radius(n,w)
    count = s.t.r.cycle_weights(n,s.c.TIMES[step]).shape[1]
    waves,images = {},{}
    for L in sides:
        if L*n>3*(count-2)+r:
            images[str(L)] = "outside"
            continue
        pulse = p.propagator(n,step,L,r)
        if L==0:
            reference = pulse
        else:
            images[str(L)] = peak(pulse-reference)
        waves[L] = p.transform(pulse,r)
    rows,changes,errors = {},{},{}
    for axis in s.l.NORMALS:
        case = f"{label}-{axis}"
        fields = {int(L):{k:np.asarray(u) for k,u in row.items()}
                  for L,row in STATIC["rows"][case].items()}
        weight = p.weights(n,w,shape,pl,axis)
        kernels = {L:p.kernels(weight,step,n,h) for L,h in waves.items()}
        for i,mass in enumerate(s.t.r.MASSES):
            name = f"{case}-{step}-{i}"
            row,change = {},{}
            def solve(K,field,installed):
                return p.measure(n,step,mass,K,fields[field],fields[installed])
            def keep(k,z):
                row[k] = readings(z)
                errors["reversal"] = max(errors.get("reversal",0.),
                                          peak(z[3][:,:,2]+z[3][:,:,3]))
                if axis=="axis":
                    errors["principal"] = max(errors.get("principal",0.),peak(z[3][:,:,:2]))
            isolated = solve(kernels[0],0,0)
            keep("isolated",isolated)
            for L in sides[1:]:
                K = kernels.get(L,kernels[0])
                native = solve(K,L,L)
                fixed = solve(K,L,0)
                keep(f"native{L}",native)
                keep(f"fixed{L}",fixed)
                no_image = solve(kernels[0],L,0) if L in kernels else fixed
                change[str(L)] = [difference(native,fixed),difference(fixed,no_image),
                                  difference(no_image,isolated)]
            rows[name],changes[name] = row,change
    return dict(rows=rows,changes=changes,errors=errors,images=images)


def score():
    data,ids = collect("world-isolated-release-run",GRID,lambda x: x["sources"]==SOURCES)
    old = json.loads((HERE/"../resolution.json").read_bytes())
    boxes = json.loads((HERE/"../../boundary_results.json").read_bytes())["rows"]
    if STATIC["flags"] or not STATIC["tests"]["ok"] or not TESTS["ok"] or old["flags"]:
        raise ValueError("unresolved parent evidence")
    flags,maximum,rows,images = [],{},{},{}
    sensitivity,changes,direct = {},{},dict(unit=0,enlarged=0)
    def verify(tag,value):
        maximum[tag] = max(maximum.get(tag,0.),float(value))
        if not np.isfinite(value) or value>TOL:
            flags.append([part,tag,float(value)])
    for part in GRID["part"]:
        read = data[part,]["row"]
        images[part] = read["images"]
        for tag,x in read["errors"].items():
            verify(tag,x)
        if len(read["rows"])!=2*len(s.l.NORMALS):
            flags.append([part,"missing axes"])
        for name,all_runs in read["rows"].items():
            n,w,shape,pl,axis,step,i = name.split("-")
            if name in rows:
                raise ValueError(name)
            if name in old["rows"]:
                direct["unit"] += 1
                original = old["rows"][name]
                for j,rule in enumerate(RULES):
                    ref = np.asarray(original[rule])
                    here = np.asarray(all_runs["native1"])
                    verify("peak",peak(here[:,2*j]-ref[:,0]))
                    verify("end",peak(here[:,2*j+1]-ref[:,1]))
                    verify("static",peak(here[:,9]-ref[:,5]))
            for L,parts in read["changes"][name].items():
                prior = boxes.get(f"{n}-{w}-{shape}-{pl}-{step}-{L}-{i}")
                if prior is not None and axis=="axis":
                    direct["enlarged"] += 1
                    verify("small",abs(all_runs["native1"][4][10]-prior["small"]))
                    verify("large",abs(all_runs["native"+L][4][10]-prior["large"]))
                for kind,values in zip(("calibration","travelling","held"),parts,strict=True):
                    for tag,x in zip(("motion","mechanical","torque"),values,strict=True):
                        k = f"{kind}_{tag}"
                        if k not in sensitivity or sensitivity[k][0]<x:
                            sensitivity[k] = [x,name,L]
            # Complete records for all seven starts and four rules remain in each trial.
            # Preserve the three tilted readings in the compact comparison.
            rows[name] = {k:[a[6:] for a in v[4:]] for k,v in all_runs.items()}
            if step=="clock" and i=="0":
                for j,launch in enumerate(s.r.LAUNCH[4:]):
                    a = abs(rows[name]["native1"][j][0])
                    b = abs(rows[name]["isolated"][j][0])
                    block = changes.setdefault(f"{shape}-{pl}-{launch}",dict(
                        smaller=0,larger=0,within_tolerance=0))
                    block["smaller" if b<a-TOL else "larger" if b>a+TOL else "within_tolerance"] += 1
    if not min(direct.values()):
        flags.append("missing controls")
    return dict(sources=SOURCES,inputs=ids,tests=TESTS,flags=flags,maximum=maximum,
                trial_columns=COLUMNS,columns=COLUMNS[6:],launches=s.r.LAUNCH[4:],
                direct=direct,images=images,sensitivity=sensitivity,changes=changes,rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = max(z["errors"].values())>TOL
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"])
    verdict("gap" if fail else "diagnostic")
