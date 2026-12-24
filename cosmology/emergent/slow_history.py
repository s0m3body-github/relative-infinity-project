"""Replay a complete autonomous space-time record while slowing its matter drive."""
from math import cos,sin
from numba import njit
import numpy as np
from . import scheduled,carrier as c,reconstruct as r,clock_paths as q

PPM = {1:1057.5,2:264.4,4:66.1,8:16.5,16:4.13,32:1.03,64:.258}
KINDS = ("full","centre","mean","fixed")
OLD = r.OLD["groups"]["base_low_0_mid"]


@njit
def prescribed(z,start,stop,n,factor,sub,tmp):
    b = .5/n
    size = len(start)
    for i in range(size):
        a = b*(1+start[i]+(stop[i]-start[i])*sub/factor)
        ca,si = cos(a),complex(0.,-sin(a))
        for j in range(2):
            u,v,_r = c.phase(z[j,0,i],z[j,1,i],b)
            u,v,_r = c.change(u,v,ca,si)
            tmp[j,0,(i+1)%size],tmp[j,1,i-1] = u,v
    for i in range(size):
        a = b*(1+start[i]+(stop[i]-start[i])*(sub+1)/factor)
        ca,si = cos(a),complex(0.,-sin(a))
        for j in range(2):
            u,v,_r = c.change(tmp[j,0,i],tmp[j,1,i],ca,si)
            u,v,_r = c.phase(u,v,b)
            z[j,0,i],z[j,1,i] = u,v


@njit
def block(source,f,pi,n,kap,z,start,stop,tmp,signals,reference,at,count,kind,factor):
    mid = len(f)//2
    for k in range(at,at+count):
        c.kernel(source,f,pi,n,kap,0.,1)
        if kind==0:
            stop[:] = f
        elif kind==1:
            stop[:] = f[mid]
        elif kind==2:
            stop[:] = f.mean()
        if (k+1)%(n//8)==0:
            for j in range(2):
                reference[(k+1)//(n//8),j] = source[j,0,mid]+source[j,1,mid]
        for sub in range(factor):
            prescribed(z,start,stop,n,factor,sub,tmp)
            m = k*factor+sub+1
            if m%(n//8)==0:
                for j in range(2):
                    signals[m//(n//8),j] = z[j,0,mid]+z[j,1,mid]
        start[:] = stop


def replay(kind,factor,n,T):
    src = c.initial(n,"base","low",0.,.5)
    z = src.z.copy()
    tmp = np.empty_like(z)
    start,stop = src.phi.copy(),src.phi.copy()
    signals = np.empty((T*factor*8+1,2),complex)
    reference = np.empty((T*8+1,2),complex)
    signals[0] = reference[0] = z[:,:,len(start)//2].sum(axis=1)
    target = c.charge(src)
    width = min(T,12)
    shapes = []
    for t in range(0,T,width):
        dt = min(T-t,width)
        block(src.z,src.phi,src.pi,n,src.kappa,z,start,stop,tmp,signals,reference,
              t*n,dt*n,KINDS.index(kind),factor)
        mass = 1+start[len(start)//2]
        for j,angle in enumerate(c.ANGLES["base"]):
            rho = (abs(z[j])**2).sum(axis=0)
            shapes.append((c.motion.overlap(z[j],c.profile(src.x,angle,mass,1.)),
                float(rho[abs(src.x)>c.LENGTH/3].sum()/rho.sum()),float(abs(rho.sum()/n-target[j]))))
    return dict(signals=signals,reference=reference,charge=max(a[2] for a in shapes),
        overlap=float(min(a[0] for a in shapes)),tail=max(a[1] for a in shapes),
        same=float(abs(src.z-z).max()) if kind=="full" and factor==1 else None,
        min_signal=float(np.min(abs(signals))))


def events(t,phase,t0,ref,factor,distance):
    send = factor*np.interp([0.,.5,1.,2.,4.,14.,15.],ref[0]/(2*np.pi),t0)
    if max(send[4]+2*distance,send[-1])>t[-1]:
        raise ArithmeticError("missing stage")
    emit = np.stack([np.interp(send,t,row) for row in phase])
    ratio = (emit[1,6]-emit[1,5])/(emit[0,6]-emit[0,5])
    first = (emit[1,2]-emit[1,0])/(emit[0,2]-emit[0,0])
    rate = np.gradient(phase[0],t,edge_order=2)
    line = np.interp(send[1]+distance,t,rate)/np.interp(send[1],t,rate)-1
    incoming = np.interp(send[[0,2]]+distance,t,phase[0])
    interval = (incoming[1]-incoming[0])/(emit[0,2]-emit[0,0])-1
    echoes = (np.interp(send[[0,3,4]]+2*distance,t,phase[0])-emit[0,[0,3,4]])/(4*np.pi)
    return dict(line=float(line),interval=float(interval),radar=echoes.tolist(),
        growth=float(echoes[2]/echoes[0]-1),clock14=float(ratio/first-1),
        curvature=float((echoes[2]-2*echoes[1]+echoes[0])/(4*echoes[1])))


def trial(key):
    kind,stretch,mesh = key.split("_")
    n,s = int(mesh),int(stretch)
    row = replay(kind,s,n,240)
    phi,ref = [q.phase_trace(row.pop(k)) for k in ("signals","reference")]
    def evaluate(stride):
        phase = phi[:,::stride]
        origin = ref[:,::stride]
        t,t0 = [np.arange(a.shape[1])*stride/8 for a in (phase,origin)]
        measured = c.receiver(t,phase,48)
        series = measured["relative_series"]
        out = {k:events(t,phase,t0,origin,s,dist) for k,dist in (("fixed",48),("matched",48*s))}
        return dict(**out,peak=float(measured["relative"]),cycle=int(np.argmax(np.abs(series))),
                    series=series,calibration=float(measured["ratio0"]),
                    single=measured["first"][0],values=r.r.vector(measured))
    x,finer,coarser = [evaluate(k) for k in (2,1,4)]
    if row["same"] is not None:
        before = OLD[mesh]
        refrow = before["summary"] if n==96 else before
        row["old"] = float(max(abs(np.array(refrow["values"])-x["values"])))
        if n==96:
            row["old"] = max(row["old"],float(max(abs(
                np.asarray(x["series"])-before["receiver"]["relative_series"]))))
    for field in ("peak","clock14","line","interval","growth"):
        def get(a):
            return a["peak"] if field=="peak" else a["matched"][field]
        row[field+"_sample"] = [abs(get(a)-get(x)) for a in (finer,coarser)]
    return dict(**row,**x,ppm=1.e6*x["peak"],forecast=PPM[s],error_ppm=1.e6*x["peak"]-PPM[s])


def fit(x,y):
    matrix = np.column_stack((np.ones_like(x),x**-2,x**-4))
    a,b,d = np.linalg.lstsq(matrix,y,rcond=None)[0]
    return dict(intercept=float(a),A2=float(b),A4=float(d),
        residual=float(max(abs(matrix@np.array([a,b,d])-y))))


def reduce(rows,flags):
    out,fits = {},{}
    for key,v in rows.items():
        kind,stretch,mesh = key.split("_")
        if "lost" in v:
            continue
        if v["charge"]>1.e-9 or (v["same"] or 0.)>1.e-9 or v.get("old",0.)>1.e-9:
            flags.append(key)
        if v["overlap"]<.99 or v["tail"]>.01:
            flags.append(key+" localization")
        if mesh!="96":
            continue
        mid = rows.get(f"{kind}_{stretch}_48",{})
        if "ppm" not in mid:
            continue
        row = dict(ppm=v["ppm"],prediction=v["forecast"],residual=v["error_ppm"],
            mesh=abs(v["ppm"]-mid["ppm"]),sample=1.e6*max(v["peak_sample"]),
            cycle=v["cycle"],clock14=1.e6*v["matched"]["clock14"])
        for apparatus in ("fixed","matched"):
            row[apparatus] = {k:v[apparatus][k] for k in ("line","interval","growth","curvature")}
            row[apparatus]["mesh"] = {k:abs(x-mid[apparatus][k]) for k,x in row[apparatus].items()}
        out.setdefault(kind,{})[stretch] = row
    for kind in KINDS:
        for mesh in ("24","48","96"):
            data = [rows.get(f"{kind}_{s}_{mesh}",{}) for s in PPM]
            if any("peak" not in v for v in data):
                continue
            for field,y in (("peak",[v["ppm"] for v in data]),
                            ("clock14",[1.e6*v["matched"]["clock14"] for v in data])):
                fits[f"{kind}_{mesh}_{field}"] = {str(n):fit(np.array(list(PPM),float)[-n:],
                    np.array(y)[-n:]) for n in (3,4)}
    return dict(contrasts=out,fit_ppm=fits)


if __name__=="__main__":
    scheduled.study("stretch","slow_history",{**r.SOURCES,**q.SOURCES},trial,reduce)
