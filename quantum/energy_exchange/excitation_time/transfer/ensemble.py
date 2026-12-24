"""Source-calibration and detector checks. Each sample block is deterministic."""
import sys
import numpy as np
from scipy.stats import qmc
from rip_queue.science import evidence, verdict
from . import microwave as m, response, neutron as n, molecule
from .figures import DATA, read

BLOCKS = {"pulse":64, "ports":16, "optical":8}


def pulse(block):
    # Table S1 rates in nested one- and two-width boxes. Enforce physical
    # loss and each printed loss interval. No probabilities for unknown priors.
    band = 1+block//32
    u = qmc.Sobol(7,seed=823091).random_base2(12).reshape(32,128,7)[block%32]
    u = (2*u-1)*band
    prepared = {}
    for key, slc, n0, dn in [("1b",slice(0,2),6.1,.4),
                              ("1a",slice(2,4),8.3,.8),("2",slice(4,7),.017,.016)]:
        base=np.array(m.RATES[key])
        delta=np.array(m.ERRORS[key])
        pts=np.broadcast_to(base,(len(u),3)).copy()
        pts[:,:u[:,slc].shape[1]] += u[:,slc]*delta[:u[:,slc].shape[1]]
        loss=pts[:,1]-pts[:,0]/2
        ok=(loss>=0)&(abs(loss-n0)<=band*dn)
        if key=="2":
            upper=pts[:,2]-pts[:,0]
            ok &= (upper>=0)&(abs(upper-.048)<=band*.046)
        prepared[key]=pts[ok]
    runs={}
    for key,values in prepared.items():
        indices={"1a":[1],"1b":[0],"2":[2,3]}[key]
        results=[]
        for values_i in values:
            row=list(map(float,values_i))
            for i in indices:
                t0,width,amp,offset,obs=m.calibration(i)
                power=None if i<2 else float(m.measurements()[i]["setting"])
                rate=m.tones(values_i,power)
                t,x,y,ref=m.field(rate,width,.001)
                a=abs(y)
                residual=obs[:,1]-offset-amp*np.interp(obs[:,0]-t0,t,a)
                row.extend([m.peak(t,a)*1000,m.peak(t,abs(ref))*1000,
                            float(np.sqrt(np.mean(residual**2))/amp),
                            float(1000*(t@(a*a))/(a@a))])
            results.append(row)
        runs[key]=results
    return dict(band=band,rows=runs)


def ports(block):
    # Synthetic sensitivity experiment. The observed means and error bars of
    # Fig 3 give a rate noise scale. No invented shots enter the scores.
    rng=np.random.default_rng(311050+block)
    plus,minus=n.counts()
    a=n.fit_counts(0,True)
    p,q,C,shift=a["parameters"]
    phi=plus[:,0]
    ratio=1 if block%2==0 else .35
    brightness=1 if (block//2)%2==0 else 4
    noise=[0,.005,.015,.03][block//4]
    ideal=1/(1+np.sqrt(ratio)*np.exp(1j*phi))
    samples=8192
    phases=phi+rng.normal(0,noise,(samples,len(phi)))
    estimates=[]
    for scan in (plus,minus):
        estimates.append(float(np.median(scan[:,1]/scan[:,2]**2)))
    def observe(delta):
        f,b=n.ports(phases+delta,ratio)
        counts=[]
        for x,g,tau in zip((f,b),(p,q),estimates):
            mean=g*(1-C+2*C*x)
            observed=rng.poisson(mean*tau*brightness)/(tau*brightness)
            counts.append((observed/g-1+C)/(2*C))
        return counts
    forward,_=observe(0)
    upper,lower=observe(np.pi/2)
    # I+(pi/2)-I-(pi/2) is the derivative times two.
    valid=forward>0
    im=np.divide(upper-lower,4*forward,out=np.zeros_like(forward),where=valid)
    # Preserve the fraction of unphysical denominators and exclude only those
    # from the conditional quantiles.
    z=np.where(valid,im-ideal.imag,np.nan)
    return dict(ratio=ratio,brightness=brightness,sigma_phase=noise,
                effective_seconds=estimates,phi=phi.tolist(),valid=valid.mean(0).tolist(),
                quantiles=np.nanpercentile(z,[5,50,95],axis=0).tolist(),
                sign_disagreement=(np.sum((im*ideal.imag<0)&valid,axis=0)/
                                   np.maximum(valid.sum(0),1)).tolist())


def optical(block):
    # Directly compare angular phase recovery with both published angle maps.
    # Omit each contiguous group of six delay steps, preserving the 90° origin.
    period=[800/299.792458,5.304/2][block%2]
    drift=bool((block//2)%2)
    fit_full=block//4==0
    def load(name, rows):
        p=next(p for kind,p in read(DATA/name) if kind=="image" and np.shape(p["CData"])[0]==rows)
        t=np.linspace(*p["XData"],p["CData"].shape[1])
        return t,p["CData"]
    def phasor(name,rows,omit):
        t,y=load(name,rows)
        mask=np.ones(len(t),bool)
        if omit>=0:
            mask[np.array_split(np.arange(len(t)),8)[omit]]=False
        if not fit_full:
            # Remove exact second-harmonic nuisance terms before the 2ω fit.
            # Account for finite-window leakage by joint regression.
            z=4*np.pi*t[mask]/period
            X=[np.ones_like(z),np.cos(z),np.sin(z),np.cos(2*z),np.sin(2*z)]
            if drift:
                X.append(z-z.mean())
            co=np.linalg.lstsq(np.column_stack(X),y[:,mask].T,rcond=None)[0]
            ph=co[1]+1j*co[2]
        else:
            ph=molecule.harmonic(t[mask],y[:,mask],period,drift)
        return ph
    trials=[]
    for omit in range(-1,8):
        r,s,d,e=[phasor(k,rows,omit) for k,rows in
                 [("Fig4a_R_mol.fig",19),("Fig4b_S_mol.fig",19),
                  ("Fig4d.fig",181),("Fig4e.fig",181)]]
        def angles(z):
            return 1000*period*np.angle(z[len(z)//2]*z.conj())/(4*np.pi)
        a,b=angles(r),angles(s)
        # 0° and 180° have vanishing theoretical amplitude. Keep the two
        # empirical endpoints in the separate full-angle transfer.
        ref=angles(e)[10:180:10]
        rows=slice(1,18)
        trial=dict(omitted=omit, full_mirror=molecule.rms(a[::-1]-b),
                   mirror=molecule.rms(a[::-1][rows]-b[rows]),
                   same=molecule.rms(a[rows]-b[rows]),zero=molecule.rms(b[rows]),
                   reference=molecule.rms(ref-b[rows]),
                   reference_R=molecule.rms(angles(d)[10:180:10]-a[rows]),
                   observed=b.tolist(),predicted=a[::-1].tolist(),standard=ref.tolist())
        trials.append(trial)
    return dict(period=period,drift=drift,add_4omega=not fit_full,trials=trials)


def summarize(packets):
    groups={k:{} for k in BLOCKS}
    for params,files in packets:
        groups[params["branch"]][int(params["block"])]=files["packet.json"]
    for key,num in BLOCKS.items():
        if set(groups[key])!=set(range(num)):
            raise ValueError(f"missing block {key}")
    result={}
    for band in [1,2]:
        scans={}
        for key,ix in [("1b",[0]),("1a",[1]),("2",[2,3])]:
            rows=np.array([v for pkt in groups["pulse"].values() if pkt["band"]==band
                           for v in pkt["rows"][key]])
            stats=[]
            for j,i in enumerate(ix):
                data=m.measurements()[i]
                forward,ref,shape,centroid=rows[:,3+j*4:7+j*4].T
                z=(float(data["delay_ns"])-forward)/float(data["printed_plus_minus_ns"])
                stats.append(dict(i=i,forward=[float(min(forward)),float(max(forward))],
                                  z=[float(min(z)),float(max(z))],
                                  centroid=[float(min(centroid)),float(max(centroid))],
                                  shape=[float(min(shape)),float(max(shape))],
                                  largest_numerical_gap_ns=float(max(abs(forward-ref)))))
            scans[key]=dict(accepted=len(rows),statistics=stats)
            for limit in [1,2]:
                ok=np.ones(len(rows),bool)
                for j,i in enumerate(ix):
                    data=m.measurements()[i]
                    ok &= abs(rows[:,3+j*4]-float(data["delay_ns"]))<=limit*float(data["printed_plus_minus_ns"])
                scans[key][f"joint_at_{limit}"]=int(ok.sum())
        result[f"box_{band}"]=scans
    result["optical"]=[{k:v for k,v in row.items() if k!="trials"}|
        {k:[v[k] for v in row["trials"]] for k in ("mirror","same","zero","reference","full_mirror","reference_R")}
        for _,row in sorted(groups["optical"].items())]
    result["ports"]=[]
    for _,row in sorted(groups["ports"].items()):
        # Closest sampled phases to extinction and constructive interference.
        idx=[int(np.argmin(abs(np.cos(np.array(row["phi"])/2)))),
             int(np.argmax(abs(np.cos(np.array(row["phi"])/2))))]
        result["ports"].append({k:row[k] for k in ("ratio","brightness","sigma_phase")}|
            {k:[row[k][i] for i in idx] for k in ("phi","valid","sign_disagreement")})
    return result


def main(branch, block="0"):
    if branch=="score":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("signed-ensemble")
        evidence("joint",dict(summarize(packets),inputs=hashes))
    else:
        evidence("packet",dict(pulse=pulse,ports=ports,optical=optical)[branch](int(block)))
    verdict("diagnostic")


if __name__=="__main__":
    main(*sys.argv[1:])
