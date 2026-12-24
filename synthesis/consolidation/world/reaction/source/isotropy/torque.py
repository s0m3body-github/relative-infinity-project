"""Compare spatial torque from the actual compact emission before and after calibration."""
import json
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import fixed as f, spatial as v

HERE,q,m,t = f.HERE,f.q,f.m,f.t
NAME = "world-isotropy-torque-run"
RECIPE = HERE.parents[5]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("spatial.md","spatial.py","test_spatial.py","spatial_check.py","spatial_tests.json",
         "fixed_results.json","torque.py","../rotation/flux/current.py","../rotation/flux/response.py",
         "../rotation/flux/isolated/release.py","../rotation/flux/resolution.json")
SOURCES = {**f.SOURCES,**{v:sha(HERE/v) for v in FILES},"torque":sha(RECIPE)}
TESTS = json.loads((HERE/"spatial_tests.json").read_bytes())


def run(part):
    model,n,w,shape,pl,axis = part.split("-")
    n,w = int(n),int(w)
    z = v.packet(model,n,w,shape,pl,axis)
    r = z["r"]
    box = v.field(z,q.periodic(model,r,n),n,1)
    sky = v.field(z,q.infinite(model,r,2*r+84),n,0)
    key = f"{model}-{n}-{w}-{shape}"
    B,D = f.install(key,pl,z["h"])
    errors = dict(power=z["error"],**v.check_field(sky,dict(B=B,D=D)))
    rows,changes,meshes = {},{},{}
    for step in ("clock","half"):
        a = m.clock(model,step)
        N,bound = f.enlarge(model,n,w,a,r)
        meshes[step] = [N,bound]
        unit = v.dynamic(z,model,n,n,step)
        enlarged = v.dynamic(z,model,n,N,step) if N!=n else unit
        for index,mass in enumerate(t.r.MASSES):
            label = f"{part}-{step}-{index}"
            def measure(pair,field,installed):
                return v.p.measure(n,step,mass,pair,field,installed)
            trials = dict(native=measure(unit,box,box),fixed=measure(unit,box,sky),
                          isolated=measure(enlarged,sky,sky))
            trials["wave"] = measure(enlarged,box,sky) if N!=n else trials["fixed"]
            rows[label] = {k:v.prior.readings(u) for k,u in trials.items()}
            changes[label] = {name:v.prior.difference(trials[x],trials[y])
                              for name,x,y in (("calibration","native","fixed"),
                                               ("travelling","fixed","wave"),("held","wave","isolated"))}
            for x,u,b,curves in trials.values():
                errors["reversal"] = max(errors.get("reversal",0.),
                                         v.prior.peak(curves[:,:,2]+curves[:,:,3]))
                if axis=="axis":
                    errors["principal"] = max(errors.get("principal",0.),v.prior.peak(curves[:,:,:2]))
                if not np.isfinite(curves).all():
                    raise ArithmeticError("angular trace")
    return dict(rows=rows,changes=changes,errors=errors,meshes=meshes)


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    old = json.loads((HERE/f.FILES[3]).read_bytes())
    direct = json.loads((HERE/FILES[-1]).read_bytes())
    motion = json.loads((HERE/"fixed_results.json").read_bytes())
    flags = [] if TESTS["ok"] and not any(z["flags"] for z in (old,direct,motion)) else ["controls"]
    rows,maximum,meshes,largest,cut = {},{},{},{},{}
    original,previous,controls = 0,0,0
    for part in GRID["part"]:
        def check(tag,x):
            maximum[tag] = max(maximum.get(tag,0.),float(abs(x)))
            if not np.isfinite(x) or abs(x)>f.TOL:
                flags.append([part,tag,float(x)])
        z = data[part,]["row"]
        meshes[part] = z["meshes"]
        for k,x in z["errors"].items():
            check(k,x)
        if max(x[1] for x in z["meshes"].values())>=1.e-26:
            flags.append([part,"images"])
        for key,trials in z["rows"].items():
            if key in rows:
                raise ValueError(key)
            model,n,w,shape,pl,axis,step,index = key.split("-")
            if key in motion["rows"]:
                original += 1
                for field,launches in trials.items():
                    ref = motion["rows"][key][field]
                    for j,k,h in ((4,10,0),(4,11,1),(5,11,8),(6,11,9)):
                        check("mechanical_"+field,launches[j][k]-ref[h])
            elif axis=="axis":
                flags.append([key,"missing motion"])
            name = key.split("-",1)[1]
            if model=="old" and name in old["rows"]:
                previous += 1
                for tag,prior in (("native","native1"),("fixed","fixed1"),("isolated","isolated")):
                    read = np.asarray(trials[tag])[4:,6:]
                    target = np.asarray(old["rows"][name][prior])
                    check("earlier_"+tag,np.max(abs(read-target)))
            if model=="old" and name in direct["rows"]:
                controls += 1
                for j,rule in enumerate(v.prior.RULES):
                    target = np.asarray(direct["rows"][name][rule])
                    read = np.asarray(trials["native"])
                    check("instrument_"+rule,np.max(abs(target[:,:2]-read[:,2*j:2*j+2])))
            for tag,line in z["changes"][key].items():
                for label,x in zip(("position","mechanical","torque"),line):
                    k = tag+"_"+label
                    if k not in largest or x>largest[k][0]:
                        largest[k] = [x,key]
            # Complete arrays for all seven launches and field preparations are
            # in each verified trial. Preserve the three tilted starts here.
            rows[key] = {tag:a[4:] for tag,a in trials.items() if tag!="wave"}
            if n=="512" and index=="0":
                cut[key] = dict(native=[z[6] for z in trials["native"][4:]],
                                isolated=[z[6] for z in trials["isolated"][4:]],
                                mechanical=trials["isolated"][4][10])
    if not min(original,previous,controls) or not cut:
        flags.append("missing controls")
    return dict(sources=SOURCES,inputs=ids,tests=TESTS,flags=flags,maximum=maximum,
                columns=v.prior.COLUMNS,launches=v.s.r.LAUNCH[4:],meshes=meshes,
                original=original,previous=previous,controls=controls,largest=largest,
                cut=cut,rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = max(z["errors"].values())>f.TOL
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"])
    verdict("gap" if fail else "diagnostic")
