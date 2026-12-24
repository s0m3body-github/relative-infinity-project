"""Profile one signed singlet radial or quadrupole coefficient with all others frozen."""

import json
from pathlib import Path
import numpy as np
from .backward_comparison import intervals
from .backward_ladder import witnesses
from .data import sha
from .matrix_search import Detector, couplings
from .shape_beams import scale, use_rows

DIRECTIONS = {"P-inner":(1,(1.,0.)), "P-outer":(1,(0.,1.)), "P-sum":(1,(2**-.5,2**-.5)),
              "P-difference":(1,(2**-.5,-2**-.5)), "D":(2,(1.,))}


def perturbation(j,v):
    d=np.zeros(11)
    if j==2:
        d[9]=1
    else:
        d[3:6]=[v[0]**2,v[1]**2,v[0]*v[1]]
    return d


def constraints(record,seed,law,j,v):
    rows=use_rows(record)
    by_angle=[dict(r,channel=c) for r in rows for c in ("two_s","two_p")]
    det=Detector(record,by_angle)
    factor=scale(law,record["energy"])
    p=seed*factor
    k=couplings("spin-matrix",p[None],j)[0,0]
    g=det.modes[j][0][0]
    # Matrix determinant lemma for a real rank-one change of the singlet K.
    pole = factor*(v @ g @ np.linalg.solve(np.eye(len(v))+k@g,v))
    den=np.array([1.,2*pole.real,abs(pole)**2])
    d=perturbation(j,v)*factor
    def absolute(x):
        return det.predict("spin-matrix",p+x*d)[0].reshape(len(rows),2)
    # After multiplication by |1+x*pole|² the absolute yields are quadratic.
    h=1/max(1,abs(pole))
    y0=absolute(0)
    plus=absolute(h)*abs(1+h*pole)**2
    minus=absolute(-h)*abs(1-h*pole)**2
    poly=np.stack((y0,(plus-minus)/(2*h),(plus+minus-2*y0)/(2*h*h)),axis=-1)
    for x in (-1.71,-.62*h,.43*h,.085,1.3):
        expect=(poly @ np.array([1,x,x*x]))/abs(1+x*pole)**2
        np.testing.assert_allclose(expect,absolute(x),rtol=2e-7,atol=2e-12)
    lo,hi=intervals(rows)
    out=[]
    for i,r in enumerate(rows):
        s,p2=poly[i]
        ch=r["channel"]
        if ch=="s_over_p":
            num,div=s,p2
        else:
            num={"two_s":s,"two_p":p2,"excitation":s+p2}[ch]
            div=den
        out.append((num-lo[i]*div,hi[i]*div-num))
    return rows,np.asarray(out)


def feasible(polys,bounds):
    # Each inequality must be >=0. Find crossings before checking signs.
    low,high=bounds
    cuts=[low,high]
    qs=polys.reshape(-1,3)
    for c,b,a in qs:
        for x in np.roots([a,b,c]):
            if abs(x.imag)<1e-10 and low<x.real<high:
                cuts.append(float(x.real))
    cuts=sorted(set(cuts))
    def inside(x):
        return bool(np.all(qs @ np.array([1,x,x*x])>=0))
    regions=[]
    for left,right in zip(cuts,cuts[1:]):
        if inside((left+right)/2):
            if regions and regions[-1][1]==left:
                regions[-1][1]=right
            else:
                regions.append([left,right])
    # Isolated roots are evaluated to rounding accuracy only.
    for x in cuts:
        if all(x<a or x>b for a,b in regions) and inside(x):
            regions.append([x,x])
    return sorted(regions)


def run(root):
    manifest=json.loads((root/"manifest.json").read_bytes())
    records={}
    for m in ("34","36","angular","radial"):
        for e in (54.4,50):
            p=root/f"{m}-{e:g}.json"
            if sha(p)!=manifest[p.name]["sha256"]:
                raise ValueError("Detector checksum mismatch")
            records[m,e]=json.loads(p.read_bytes())["files"]["matrix-detector.json"]["data"]
    results={}
    for law,w in witnesses().items():
        seed=np.array(w["strengths"])
        for name,(j,vector) in DIRECTIONS.items():
            v=np.array(vector)
            d=perturbation(j,v)
            # All reference-energy coefficients stay inside the 8 Hartree box.
            edges=np.sort(np.array([(-8-seed[d!=0])/d[d!=0],(8-seed[d!=0])/d[d!=0]]),axis=0)
            bounds=[float(max(edges[0])),float(min(edges[1]))]
            groups={k:[] for k in ("angular-140","original-72","original-and-angular-140","four-targets")}
            for (m,e),r in records.items():
                rows,ps=constraints(r,seed,law,j,v)
                groups["four-targets"].extend(ps)
                if m in ("34","36"):
                    groups["original-72"].extend(ps)
                    groups["original-and-angular-140"].extend(ps)
                if (m,e)==("angular",54.4):
                    ix,=[i for i,t in enumerate(rows) if t["angle"]==140 and t["channel"]=="s_over_p"]
                    groups["angular-140"].append(ps[ix])
                    groups["original-and-angular-140"].append(ps[ix])
            result={k:feasible(np.asarray(vals),bounds) for k,vals in groups.items()}
            for group,regions in result.items():
                for a,b in regions:
                    # Independent midpoint replay, using production detector and printed bands.
                    x=(a+b)/2
                    for (m,e),r in records.items():
                        use=use_rows(r)
                        if group!="four-targets" and (group=="angular-140" or m not in ("34","36")):
                            use=[t for t in use if (m,e,t["angle"],t["channel"])==("angular",54.4,140,"s_over_p")
                                 and group!="original-72"]
                        if use:
                            y=Detector(r,use).predict("spin-matrix",(seed+x*d)*scale(law,e))[0]
                            lo,hi=intervals(use)
                            if np.any((y<lo-2e-12)|(y>hi+2e-12)):
                                raise ArithmeticError("Profile example fails independent replay")
            results[law+"/"+name]=dict(bounds=bounds,regions=result)
    return results


if __name__=="__main__":
    print(json.dumps(run(Path("build/brain-compute/satellites/inputs")),indent=2))
