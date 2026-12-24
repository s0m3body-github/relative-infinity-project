"""Reconstruct spring and inertia using one surveyed material distribution."""
from itertools import product
from pathlib import Path
import json
import sys
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import tu

HERE = Path(__file__).parent
FILES = ("tu.py","assembly.md","assembly.py","test_assembly.py","tu_results.json")
SOURCES = {k:sha(HERE/k) for k in FILES}
PRIOR = json.loads((HERE/"tu_results.json").read_text())
B = np.r_[0.,np.array(PRIOR["prior_settings"]["mm"])/1000]
MIX = np.array(PRIOR["prior_settings"]["weights"])
MODES = ("main","negativeX","negativeY","both","taper","gap","text","uniform",
         "fixed","level","incl","glass","coated","aligned")
GRID = dict(part=["tests",*(f"{i}_{mode}_{n}" for i,mode,n in product(range(2),MODES,(4,8)))])


def cylinder(height,diameter,top,inner,slope,n):
    """Annulus with a taper of the outer diameter, in millimetres."""
    u,w = np.polynomial.legendre.leggauss(n)
    z = top+height*(u-1)/2
    square = ((diameter-slope*(u+1)*height/2)/2)**2
    span = square-(inner/2)**2
    r = np.sqrt((inner/2)**2+span[:,None]*(1+u)/2)
    angle = np.arange(4*n)*np.pi/(2*n)
    x = r[:,:,None]*np.cos(angle)
    y = r[:,:,None]*np.sin(angle)
    z = np.broadcast_to(z[:,None,None],x.shape)
    volume = np.outer(w*span,w)*np.pi*height/(16*n)
    return (np.column_stack((x.ravel(),y.ravel(),z.ravel())),
            np.broadcast_to(volume[:,:,None],x.shape).ravel())


def coat(mode,n):
    xyz,weights = [],[]
    for axis,side in product(range(3),(-1,1)):
        p,w = tu.nodes(n,axis,side)
        a = (1.,.824,.782)[axis]
        if axis==2 and side>0:
            b,c,d = (.52,.30,.0146) if mode=="text" else (.51,.286,.0133)
            a = b-c*np.exp(-abs(p[:,0])/d)
        xyz.append(p)
        weights.append(w*(1. if mode=="uniform" else a))
    mass = np.concatenate(weights)
    return np.vstack(xyz),mass*(tu.LAYER/mass.sum())


def parts(mode,n):
    x,w = tu.nodes(n)
    missing = tu.CHIPS[:,3]*1.e-8
    block = tu.GLASS-(tu.LAYER if mode=="incl" else 0.)
    out = dict(glass=(x,w*((block-missing.sum())/w.sum())),
               chips=(tu.CHIPS[:,:3]*.001,missing))
    if mode=="glass":
        return out
    out["layer"] = coat(mode,n)
    if mode=="coated":
        return out
    xy = [.015*(-1 if mode in ("negativeX","both") else 1),
          .016*(-1 if mode in ("negativeY","both") else 1)]
    if mode=="aligned":
        xy = [0.,0.]
    def add(name,mg,solids):
        p = np.vstack([v[0] for v,sign in solids])
        weight = np.concatenate([sign*v[1] for v,sign in solids])
        p[:,:2] += xy
        out[name] = p/1000,weight*(mg*1.e-6/weight.sum())
    z = tu.LENGTHS[2]*500+.0133
    taper = (.04 if mode=="taper" else .02)
    add("glue",1.821,[(cylinder(.0133,12.036,z,0,0,n),1)])
    z += 10.133
    add("clamp",3469.612,[(cylinder(10.133,12.036,z,0,0,n),1),
                          (cylinder(7.798,4.010,z+7.798,0,taper,n),1)])
    z += float(mode=="gap")
    add("ferrule",773.653,[(cylinder(15.096,6.096,z+15.096,0,0,n),1),
                           (cylinder(12.336,4.040,z+12.336,0,taper,n),-1),
                           (cylinder(15.096-12.336,.60,z+15.096,0,0,n),-1)])
    z += 15.096
    u,w = np.polynomial.legendre.leggauss(n)
    dims = np.array([4.079,4.071,4.053])
    p = np.stack(np.meshgrid(u,u,u,indexing="ij"),axis=-1).reshape(-1,3)*dims/2
    p[:,2] += z+dims[2]/2
    volume = np.einsum("i,j,k->ijk",w,w,w).ravel()*np.prod(dims)/8
    add("mirror",158.4937,[((p,volume),1),(cylinder(dims[2],1.177,z+dims[2],0,0,n),-1)])
    return out


def measure(i,mode,n):
    q = tu.TU[i]
    prepared = parts(mode,n)
    r = tu.rotation(q,0.,mode=="level")
    body = {k:(p@r,w) for k,(p,w) in prepared.items()}
    center = sum(w@p for p,w in body.values())/sum(w.sum() for p,w in body.values())
    shift = np.r_[center[:2],0.] if mode!="fixed" else np.zeros(3)
    terms = {}
    inertia = 0.
    curvature = np.zeros(len(B))
    first = np.zeros(2)
    for k,(x,w) in body.items():
        p = x-shift
        first += w@p[:,:2]
        angular = w@(p[:,0]**2+p[:,1]**2)
        value = tu.response(q,p,B,None,w)*tu.INERTIA
        inertia += angular
        curvature += value
        terms[k] = dict(mass=float(w.sum()),inertia=float(angular),spring=value.tolist())
    response = curvature/inertia
    coupling = float(response[0])
    contrast = coupling*tu.G0*1.e-5/tu.CORRECTION
    return dict(inertia=float(inertia),spring=curvature.tolist(),terms=terms,first=first.tolist(),
                centre=center.tolist(),coefficient=coupling,relative_ppm=(coupling/q["coefficient"]-1)*1.e6,
                inertial_ppm=float((inertia/tu.INERTIA-1)*1.e6),
                printed_I=float(curvature[0]/tu.INERTIA),
                mixture_ratio=float(MIX@response[1:]/coupling),
                contrast=contrast,residual=contrast-q["difference"],
                implied=q["difference"]*1.e5*tu.CORRECTION/coupling)


def run(k):
    if k=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_assembly")
        z = unittest.TextTestRunner().run(suite)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    i,mode,n = k.split("_")
    return measure(int(i),mode,int(n))


def compare():
    parents,ids = collect("world-assembly-run",GRID,lambda q:q["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in parents.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    a,b = tu.TU
    measured = a["difference"]/b["difference"]
    calibration = a["coefficient"]/b["coefficient"]
    # Independent statistical errors on the two published frequency reductions.
    error = measured*np.hypot(a["statistical"]/a["difference"],b["statistical"]/b["difference"])
    profiles = {}
    for mode in MODES:
        f,g = (rows[f"{i}_{mode}_8"] for i in range(2))
        value = f["coefficient"]/g["coefficient"]
        shift = [rows[f"{i}_{mode}_4"]["relative_ppm"]-row["relative_ppm"]
                 for i,row in enumerate((f,g))]
        if max(map(abs,shift))>1.e-3:
            flags.append(mode+"/refine")
        profiles[mode] = dict(ppm=[f["relative_ppm"],g["relative_ppm"]],ratio=value,
                              residual=value-measured,shift=shift,
                              mixture_ratio=[f["mixture_ratio"],g["mixture_ratio"]])
    return dict(tests=tests,inputs=ids,sources=SOURCES,flags=flags,data=rows,profiles=profiles,
                observed=measured,reference=calibration,statistical=float(error),mm=(B*1000).tolist())


if __name__=="__main__":
    if len(sys.argv)>1:
        k = sys.argv[1]
        z = run(k)
        evidence("reading",dict(parameters=dict(part=k),sources=SOURCES,row=z))
        verdict("gap" if not z.get("ok",True) else "diagnostic")
    else:
        z = compare()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
