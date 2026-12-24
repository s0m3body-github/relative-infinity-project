"""Reconstruct the archived and new CCD traces, preserving the primary single Gaussian."""
import numpy as np
from .. import study as s


def fit(counts,shift,radius=12):
    a=counts[:,12-radius:13+radius]
    pixels=np.arange(-radius,radius+1)+shift
    total=a.sum(1)
    w=a/total[:,None]
    centre=w@pixels
    dx=pixels-centre[:,None]
    width=np.sqrt(np.sum(w*dx**2,axis=1))
    skew=np.sum(w*dx**3,axis=1)/width**3
    frame=s.camera.fit(dict(pixels=pixels,counts=a,mass=total,first=a@pixels))
    def displacement(x):
        return ((x-x[0])/s.camera.PIXEL).tolist()
    return dict(image=displacement(np.asarray(frame["fitted_centres_px"])),
                pixel=displacement(centre),skew=skew.tolist(),sigma_px=width.tolist(),
                fit_error=frame["fit_residual_norm"],fwhm_px=frame["end_width_px"])


def details(d,groups,p,packet):
    def avg(k):
        return np.mean([g[p]["data"][k] for g in groups],axis=0)
    a=avg("normal")
    fits={k:fit(avg(k),shift) for k,shift in (("normal",0.),("left",-.35),("right",.35),("broad",0.))}
    fits["narrow_window"]=fit(a,0.,10)
    np.testing.assert_allclose(fits["normal"]["image"],packet["image"],rtol=0.,atol=2.e-6)
    observations=s.observations(d)
    for f in fits.values():
        for key in ("image","pixel"):
            f[key+"_z"]=[(v-m)/err if err else None for v,(m,err) in zip(f[key],observations,strict=True)]
    return dict(normal_counts=a.tolist(),fits=fits,
                all_counts={k:avg(k).tolist() for k in ("broad","left","right")},
                edge=(avg("edge")/avg("mass")).tolist(),
                outside_pixels=(1-a.sum(1)/avg("mass")).tolist())


def archived(entries):
    data={}
    for p,files in entries:
        v=files["cloud.json"]
        if any(v[k]!=x for k,x in p.items()) or p["level"]!="main":
            raise ValueError("baseline identity")
        data[p["drive"],p["law"],p["twist"],p["block"]]=v
    if len(data)!=96:
        raise ValueError("baseline sectors")
    out={}
    for d in ("weak","strong"):
        for law in ("local","wave"):
            groups=[s.unpack(d,"main",law,[data[d,law,k,str(j)] for j in range(12)]) for k in ("-0.5","0.5")]
            for p in s.PREPS:
                packet=s.display(d,groups,p)
                out["/".join((d,law,p))]=dict(case=packet,profiles=details(d,groups,p,packet))
    return out


if __name__=="__main__":
    import unittest
    from rip_queue.parallel_reductions import parents
    from rip_queue.science import evidence, verdict
    from .test_resolution import Resolution
    from .. import review
    if not unittest.TextTestRunner().run(Resolution("test_readout")).wasSuccessful():
        raise AssertionError("detector")
    entries,hashes=parents("tube2-trap")
    rows=archived(entries)
    old=review.read(review.ROOT/"complete.json")["data"]["trajectories"]
    for k,item in rows.items():
        d,law,p=k.split("/")
        np.testing.assert_allclose(item["case"]["image"],old[p+"/"+law][d]["image"],atol=2.e-6,rtol=0.)
    evidence("profiles",dict(rows=rows,inputs=hashes))
    verdict("diagnostic")
