"""J1906 channel-level calibration checks on original profile archives."""
import numpy as np
from astropy.io import fits
from rip_queue.science import dataset,evidence,verdict
from . import poles


def read(index):
    root=dataset("j1906-profiles")/"build/public-clock-data/j1906"
    path=sorted(root.glob("*.fits"))[index]
    dates,b,_=poles.inputs()
    with fits.open(path,memmap=False) as ff:
        a=ff[0].header
        hd=ff["SUBINT"].header
        r=ff["SUBINT"].data[0]
        ht=ff["HISTORY"].data
        n=hd["NCHAN"]
        bins=hd["NBIN"]
        freq=r["DAT_FREQ"].astype(float)
        w=r["DAT_WTS"].astype(float)
        y=r["DATA"].reshape(4,n,bins).astype(float)
        for key in ("DAT_SCL","DAT_OFFS"):
            v=r[key].reshape(-1,n,1)
            if key=="DAT_SCL":y*=v
            else:y+=v
        info={key:str(a.get(key)) for key in ("BACKEND","FD_POLN","FD_HAND","BE_DCC","FD_SANG","FD_XYPH","BE_PHASE","OBSFREQ")}
        assert b[index]==info["BACKEND"].strip() and abs(int(path.name[:5])-dates[index])<3
        info["sample"]=[str(hd.get("TBIN")),str(ht[-1]["TBIN"]) if "TBIN" in ht.names else None,
                        str(r["PERIOD"]) if "PERIOD" in ff["SUBINT"].columns.names else None]
        info["tables"]=[h.name for h in ff]
        centre=float(a["OBSFREQ"]) or float(np.mean(freq))
        info.update(file=path.name,mjd=float(dates[index]),centre=centre,dt=float(ht[-1]["TBIN"]),
                    nbin=bins,dm=float(hd["DM"]),n=n,weight=[float(w.min()),float(w.max())],
                    freq=[float(freq.min()),float(freq.max())],nused=int(sum(w>0)),
                    shape=list(r["DATA"].shape),columns=list(ff["SUBINT"].columns.names),
                    history=[str(rec["PROC_CMD"]) for rec in ht][-5:])
        if hd["POL_TYPE"].strip()=="AABBCRCI":
            assert a["FD_POLN"].strip()=="LIN"
            y=np.stack([y[0]+y[1],y[0]-y[1],2*y[2]])
        else:
            assert hd["POL_TYPE"].strip()=="IQUV"
            y=y[:3]
        if b[index]=="BON" and dates[index]<54500:y[1:]*=-1
        use=w>0
        return info,freq[use],w[use],y[:,use]


def rotation(x,bins):
    n=x.shape[-1]
    return np.fft.irfft(np.fft.rfft(x)*np.exp(2j*np.pi*bins[:,None]*np.fft.rfftfreq(n)),n=n)


def combine(f,w,y,rm):
    a,b,c=y
    weights=w/w.sum()
    return weights@a,(weights*np.exp(-2j*rm*(299.792458/f)**2))@(b+1j*c)


def aligned(index,constant=4148.808):
    info,f,w,y=read(index)
    if not (217<info["dm"]<218 and .143<info["dt"]*info["nbin"]<.145):
        raise ValueError(info["file"])
    shift=constant*info["dm"]*(f**-2-info["centre"]**-2)/info["dt"]
    return info,f,w,rotation(y-y.mean(axis=-1,keepdims=True),shift)


def features(index):
    info,f,w,y=aligned(index)
    i,l=combine(f,w,y,152.3)
    k=np.arange(len(i))
    smooth=sum(np.roll(i,d) for d in range(-4,5))/9
    a=int(smooth.argmax())
    windows=[]
    for pos in (a,(a+1024)%2048):
        use=np.arange(pos-225,pos+225)%2048
        pk=int(use[smooth[use].argmax()])
        z=l[np.arange(pk-20,pk+21)%2048]
        slope=np.angle(np.vdot(z[:-2],z[2:]))/(4*2*np.pi/2048)
        windows.append([pk,round(float(smooth[pk]/np.std(i)),2),round(float(slope),2)])
    return [index,info["mjd"],info["BACKEND"],info["centre"],windows]


def inspect(index):
    i,f,w,y=read(index)
    w=w/w.sum()
    z=y-y.mean(axis=-1,keepdims=True)
    delay=4148.808*i["dm"]*(f**-2-i["centre"]**-2)/i["dt"]
    lam=(299.792458/f)**2
    i["tests"]=[]
    for s in (0,1,-1):
        a,b,c=rotation(z,s*delay)
        intensity=w@a
        row=dict(direction=s,peak=int(intensity.argmax()),strength=float(np.linalg.norm(intensity)),linear={})
        for rm in (-152.3,0.,152.3):
            p=(w*np.exp(-2j*rm*lam))@(b+1j*c)
            row["linear"][str(rm)]=[float(np.linalg.norm(p)),int(abs(p).argmax())]
        i["tests"].append(row)
    return i


if __name__=="__main__":
    evidence("channel",dict(samples=[inspect(i) for i in [0,8,9,13,14,16,24,46]]))
    verdict("diagnostic")
