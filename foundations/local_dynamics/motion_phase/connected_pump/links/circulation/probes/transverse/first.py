"""Frozen early comparison before the slow multi-cycle transfer jobs finish."""
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
import numpy as np
from .. import environment
from . import study


def read():
    data, hashes = parents(("diagonal-speed","diagonal-axial","diagonal-return","contact-predict"),
                           lambda p:"old" if "arm" in p else "new")
    groups={}
    old={}
    for p,files in data:
        if "arm" in p:
            a = files["return.json"]
            if any(a[k]!=v for k,v in p.items()):
                raise ValueError("contact")
            d=p["drive"]
            field="slope" if d in ("forward","sliding") else "image"
            old.setdefault(d+"/"+p["level"],{})[p["arm"]]={
                m:environment.measured(d,a[m][field]) for m in ("local","wave")}
            continue
        row=files["sector.json"]
        if any(row[k]!=v for k,v in p.items()) or row["drive"]!="5":
            raise ValueError("sector")
        key=(p["geometry"],p["level"])
        i=int(p["block"])
        a=study.WIDTH*i
        np.testing.assert_allclose(row["ks"],study.points(p["level"])[a:a+study.WIDTH],atol=1.e-14)
        groups.setdefault(key,{})[i]=row["rows"]
    if set(groups)!={("full","base"),("full","match"),("projected","surface"),("bare","surface")}:
        raise ValueError("incomplete")
    if set(old)!={"forward/small","sliding/small","sliding/nominal","5/nominal","2.5/nominal","15/nominal"} or any(set(q)!={"bare","store"} for q in old.values()):
        raise ValueError("contact controls")
    new={}
    for (g,l),values in groups.items():
        new[g+"/"+l]=study.reduce("5",l,[row for i in range(len(values)) for row in values[i]])
    return dict(predictions=new,prior=old,inputs=hashes)


if __name__=="__main__":
    evidence("early",read())
    verdict("diagnostic")
