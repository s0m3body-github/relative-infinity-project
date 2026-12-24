"""Audit published measurement products without selecting any physical model."""
import csv
from pathlib import Path
import numpy as np
from astropy.coordinates import get_body_barycentric, SkyCoord
from astropy.time import Time
import astropy.units as u
from rip_queue.data import sha
from rip_queue.science import evidence, verdict

DATA = Path(__file__).with_name("data")


def sightlines():
    # Singha et al., Table 2. Use great-circle distance, including wrap at zero.
    target = SkyCoord(l=9.96610*u.deg,b=2.87698*u.deg,frame="galactic")
    rows = []
    for file,kind,n in (("GCdata","cluster",45),("psr_dist_data","parallax",126),
                        ("scattering_database_nov2025","scattering",569)):
        with np.load(DATA/(file+".npz"),allow_pickle=False) as t:
            if kind=="cluster":
                names = np.where(t["name"]=="none",t["ngc_name"],t["name"])
            else:
                names = t["jnames" if kind=="parallax" else "psr_names"]
            assert len(names)==n
            sep = target.separation(SkyCoord(l=t["gl"]*u.deg,b=t["gb"]*u.deg,frame="galactic")).deg
            for i,name in enumerate(names):
                r = dict(kind=kind,name=str(name),degrees=float(sep[i]),dm=float(t["dm"][i]))
                if kind=="scattering":
                    r["ms"] = float(t["tau"][i])
                else:
                    err = ("deminus","deplus") if kind=="parallax" else ("dkpc_err",)*2
                    r["distance_kpc"] = [float(t[key][i]) for key in ("dkpc",*err)]
                rows.append(r)
    rows.sort(key=lambda r:r["degrees"])
    distances = [r for r in rows if "distance_kpc" in r]
    return dict(target_matches=[r for r in rows if "1757-1854" in r["name"].replace("−","-")],
                closest=distances[:8],closest_scattering=[r for r in rows if "ms" in r][:4],
                within={str(d):sum(r["degrees"]<=d for r in distances) for d in (1,2,5,10)})


def design(extra):
    lines = (DATA/("J1537+1155.pmpar.in"+extra)).read_text().splitlines()
    data = [l.split() for l in lines if l[:1].isdigit()]
    assert len(data)==13
    years,ra,era,dec,edec = zip(*data)
    time = Time(np.asarray(years,float),format="decimalyear",scale="tdb")
    pos = SkyCoord(list(ra),list(dec),unit=(u.hourangle,u.deg))
    ra0,dec0 = pos.ra.rad[0],pos.dec.rad[0]
    east = np.array([-np.sin(ra0),np.cos(ra0),0])
    north = np.array([-np.sin(dec0)*np.cos(ra0),-np.sin(dec0)*np.sin(ra0),np.cos(dec0)])
    earth = get_body_barycentric("earth",time,ephemeris="builtin").xyz.to_value(u.au)
    dt = (time.mjd-57964)/365.25
    # Tangent plane. Two position offsets, two proper motions and one parallax.
    d = np.zeros((2,len(dt),5))
    d[0,:,0],d[1,:,1] = 1,1
    d[0,:,2],d[1,:,3] = dt,dt
    d[0,:,4],d[1,:,4] = -east@earth,-north@earth
    y = np.array([(pos.ra-pos.ra[0]).mas*np.cos(dec0),(pos.dec-pos.dec[0]).mas])
    sigma = np.array([np.asarray(era,float)*15000*np.cos(dec0),np.asarray(edec,float)*1000])
    return d,y,sigma


def parallax(extra):
    d,y,sigma = design(extra)
    def fit(omit=None):
        keep = np.arange(y.shape[1])!=omit
        design = (d/sigma[:,:,None])[:,keep].reshape(-1,5)
        v = (y/sigma)[:,keep].ravel()
        cov = np.linalg.inv(design.T@design)
        p = cov@design.T@v
        return dict(motion_parallax=p[2:].tolist(),errors=np.sqrt(cov.diagonal()[2:]).tolist(),
                    reduced_chi2=float(np.sum((design@p-v)**2)/(len(v)-5)),
                    residual_mas=((d@p)-y).T.tolist())
    result=fit()
    result["omit_each_parallax"]=[fit(i)["motion_parallax"][-1] for i in range(y.shape[1])]
    return result


def clocks():
    with (DATA/"ratio_data.csv").open() as fp:
        for _ in range(5): next(fp)
        data = list(csv.DictReader(fp,delimiter=";"))
    get = lambda key: np.array([float(a[key]) for a in data])
    group = np.array([a["Campaign"] for a in data])
    y = get("Sr2-Sr1")
    first = group=="Local 1"
    remote = group=="Remote"
    assert [int(sum(group==k)) for k in ("Local 1","Remote","Local 2")]==[5,5,5]
    w = 1/get("u_tot")[first]**2
    birge = np.sqrt(np.sum(w*(y[first]-np.average(y[first],weights=w))**2)/4)
    def reduce(factor):
        scale = np.where(first,factor,1.)
        w = (get("u_tot")*scale)**-2
        # The non-lattice systematic terms are shared between campaigns.
        cov = np.diag(get("u_stat")**2)
        for key in ("u_Sr2_noL","u_Sr1_noL","u_Sr2_L","u_Sr1_L","u_grav"):
            a = get(key)
            cov += np.outer(a,a)*(1 if key.endswith("noL") else np.equal.outer(group,group))
        cov *= np.outer(scale,scale)
        def weights(mask):
            v = w*mask
            return v/v.sum()
        def obs(v):
            return [float(v@y),float(np.sqrt(v@cov@v))]
        local = weights(~remote)
        delta = weights(remote)-local
        pot,err = np.asarray(obs(delta))*1e-17*299792458**2
        return dict(local=obs(local),remote=obs(weights(remote)),potential=[float(pot),float(err)],
                    geodetic_minus_clock_z=float((3915.88-pot)/np.hypot(err,.30)),
                    pre_only=obs(weights(remote)-weights(first)),
                    post_only=obs(weights(remote)-weights(group=="Local 2")))
    return dict(birge=float(birge),reported_factor=reduce(1.7),empirical=reduce(birge),unscaled=reduce(1.))


if __name__=="__main__":
    evidence("checks",dict(j1537=parallax(""),random_only=parallax(".preliminary"),
                           j1757=sightlines(),ptb=clocks(),
                           files={p.name:sha(p) for p in DATA.iterdir() if p.is_file()}))
    verdict("diagnostic")
