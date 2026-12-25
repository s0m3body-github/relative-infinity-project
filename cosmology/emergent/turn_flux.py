"""Control volumes transported with the centres. Compare coordinate and proper units separately."""
import numpy as np
from scipy.integrate import cumulative_trapezoid, trapezoid
from scipy.signal import savgol_filter
from rip_queue.data import sha
from . import turn_reverse as r, reference_array as array, scheduled

RADII = (5,7,9)
e = r.e


def fields(a,n):
    h,b = a.h
    u,w = a.v
    hp,bp = r.motion.derivative(a.h,1/n)
    m = np.exp(h+b)
    first,second = [r.motion.fields(z,1/n,0.,1.) for z in a.z[:2]]
    bare = first["E"]+second["E"]
    src = first["weight"]+second["weight"]
    V = e.q.MU**2*np.exp(2*b)*h*h/e.q.ALPHA
    binding = .5*((u*u+hp*hp)/e.q.ALPHA+V)
    env = np.zeros_like(h)
    P = first["P"]+second["P"]-u*hp/e.q.ALPHA
    stress = bare-src+binding-V
    if a.kap:
        W = a.nu**2*np.exp(-2*b)/a.kap
        env = .5*((w*w+bp*bp)/a.kap+W)
        P -= w*bp/a.kap
        stress += env-W
        work = np.zeros_like(h)
    else:
        work = m*src+V
    interaction = (m-1)*src
    return np.array([bare+interaction+binding+env,P,stress,bare,interaction,binding,env,w*work,-bp*work])


def slice_fields(f,x,n):
    N = f.shape[1]
    i = int(np.floor(x*n))+N//2
    t = x*n-np.floor(x*n)
    d = n*max(RADII)
    # Integrate the periodic piecewise linear cell interpolant including both partial cells.
    y = f[:,(np.arange(-d,d+2)+i)%N]
    idx = d+np.array(RADII)[:,None]*n*np.array([-1,1])
    v = y[:,idx]
    dv = y[:,idx+1]-v
    edges = v+t*dv
    c = np.cumsum((y[:,:-1]+y[:,1:])*.5,axis=1)
    prim = np.pad(c,((0,0),(1,0)))[:,idx]+t*(v+.5*t*dv)
    return ((prim[:,:,1]-prim[:,:,0])/n).T,edges.transpose(1,2,0)


def transport(t,x,region,edges):
    speed = np.gradient(x,t,edge_order=2)
    jump = edges[:,:,0,:]-edges[:,:,1,:]
    moving = jump[:,:,1:3]-speed[:,None,None]*jump[:,:,:2]+region[:,:,7:9]
    return cumulative_trapezoid(moving,t,axis=0,initial=0.)


def physical(t,b,g,width):
    dt = t[1]-t[0]
    w = 2*round(width/dt)+1
    a = np.exp(savgol_filter(b,w,5))
    T = cumulative_trapezoid(a,t,initial=0.)
    A = savgol_filter(b,w,5,deriv=2,delta=dt)/a**2
    return T,g*a,A


def crossings(t,g,level):
    up = np.flatnonzero((g[1:]>level)&(g[:-1]<=level))
    down = np.flatnonzero((g[1:]<level)&(g[:-1]>=level))
    if not len(up) or not len(down):
        return None
    i,j = up[0],down[0]
    if j<=i or j>=len(g)-2:
        return None
    return np.array([t[k]+(level-g[k])*(t[k+1]-t[k])/(g[k+1]-g[k]) for k in (i,j)])


def work(t,R,A,level):
    ends = crossings(t,R,level)
    if ends is None:
        return None
    s = np.r_[ends[0],t[(t>ends[0])&(t<ends[1])],ends[1]]
    X,U = np.interp(s,t,R),np.interp(s,t,A)
    v = np.interp(ends,t,np.gradient(R,t,edge_order=2))
    inc = v[1]**2-v[0]**2
    size = max(X)**2-level**2
    # Stieltjes form avoids taking a third derivative of a reconstructed scale.
    predicted = -trapezoid(X*X-level**2,U)
    return dict(level=float(level),times=ends.tolist(),velocity=v.tolist(),measured=float(inc),
                predicted=float(predicted),difference=float(inc-predicted),
                A_drop=float(U[0]-U[-1]),required=float(inc/size) if size>0 else None,
                monotone=bool(np.all(np.diff(U)<=1.e-12)),maximum=float(max(X)))


def clocks(t,scale,g,width):
    if len(t)<2*width/(t[1]-t[0])+4:
        return None
    T,R,A = physical(t,scale,g,width)
    level = (20.+max(R))/2
    return dict(maximum=float(max(R)),last=float(R[-1]),mid=work(T,R,A,level),
                fixed=work(T,R,A,33.97147))


def masses(pair):
    def rest(angle):
        p = e.f.ss.model("X",16,0.)
        p.angle = angle
        return float(e.f.ss.read(p,e.f.ss.profile(p))["M"])
    return np.array([rest(.6),rest(.85 if pair=="AB" else .6)])


def difference(t,y,ends):
    a,b = ends
    def at(x):
        j = min(len(t)-1,max(1,np.searchsorted(t,x)))
        return y[j-1]+(y[j]-y[j-1])*((x-t[j-1])/(t[j]-t[j-1]))
    return at(b)-at(a)


def trial(key):
    pair,mode,ring,kick,res,hz = key.split("_")
    L,n,hz = int(ring),int(res),int(hz)
    a = r.p.launch(pair,mode,L,n,int(kick)/10000)
    x = e.grid(L,n)
    phase = r.geometry(L,n)
    centre = -L/2+10
    far = 10*n
    phi = (x-centre+L/2)%L-L/2
    # A passive material standard shares the fields. It is absent from both source and ledger.
    probe = e.f.c.profile(phi,.60,1.,1.)
    a.z = np.concatenate((a.z,np.asarray(probe)[None,:,:]),axis=0)
    bodies = r.SimpleNamespace(z=a.z[:2])
    weights = np.array([1.,1.,0.])
    positions,totals,cuts,edge,ref,cl = [],[],[],[],[],[]
    status = "horizon"
    pos = np.array([0.,20.])
    prev = float(centre)
    probe_status = "tracked"
    charge = np.sum(abs(a.z[:2])**2,axis=(1,2))/n
    loss = 0.
    for i in range(1536*hz+1):
        if i:
            array.evolve(a,n,n//hz,weights)
        try:
            q = r.centres(bodies,phase,L,pos)
        except ArithmeticError:
            status = "dispersion"
            break
        if max(abs(q-pos))>=1/hz:
            status = "speed"
            break
        pos = q
        if pos[1]-pos[0]>=L/2:
            status = "antipode"
            break
        if pos[1]-pos[0]<19.80:
            status = "return"
            break
        f = fields(a,n)
        regions,bounds = zip(*(slice_fields(f,y,n) for y in pos))
        positions.append(pos)
        cuts.append(regions)
        edge.append(bounds)
        totals.append(f.sum(axis=1)/n)
        ref.append([a.h[1,far],a.h[1].mean(),a.v[1].mean(),a.v[1,far]])
        if i%(4*hz)==0:
            loss = max(loss,float(max(abs(np.sum(abs(a.z[:2])**2,axis=(1,2))/n-charge))))
        if probe_status=="tracked":
            y,tap,amp = e.centre(a.z[2],n,phase,prev,L)
            if amp<.25 or abs(y-prev)>=1/hz or abs(tap)<1.e-5:
                probe_status="loss"
            else:
                prev = y
                cl.append([y,np.angle(tap)])
    N = len(positions)
    if N<16:
        raise ArithmeticError("short path")
    t = np.arange(N)/hz
    positions,totals,cuts,edge,ref = map(np.array,(positions,totals,cuts,edge,ref))
    gap = positions[:,1]-positions[:,0]
    flowing = np.stack([transport(t,positions[:,j],cuts[:,j],edge[:,j]) for j in (0,1)],axis=1)
    source = cumulative_trapezoid(totals[:,7:9],t,axis=0,initial=0.)
    changes = totals[:,:2]-totals[0,:2]-source
    drift = np.max(abs(changes),axis=0)
    M = masses(pair)
    reduced = M.prod()/M.sum()
    energy = {}
    for tag,level in (("fixed",33.97147),("half",.5*(20+max(gap)))):
        ends = crossings(t,gap,level)
        if ends is None or ends[0]<.5 or ends[-1]>t[-1]-.5:
            continue
        def delta(y):
            return difference(t,y,ends)
        speed = np.interp(ends+.5,t,gap)-np.interp(ends-.5,t,gap)
        dK = .5*(speed[1]**2-speed[0]**2)
        dE = delta(cuts)
        integral = delta(flowing)
        velocities = np.array([np.interp(ends+.5,t,x)-np.interp(ends-.5,t,x) for x in positions.T])
        trans = .5*M*(velocities[:,1]**2-velocities[:,0]**2)
        budget = {}
        for k,radius in enumerate(RADII):
            diff = dE[:,k,:2]-integral[:,k]
            budget[str(radius)]=dict(delta_EP=dE[:,k,:2].tolist(),from_edges=integral[:,k].tolist(),
                residual=diff.tolist(),remaining_bare=(dE[:,k,3]-trans).tolist(),
                interaction=dE[:,k,4].tolist(),h=dE[:,k,5].tolist(),b=dE[:,k,6].tolist(),
                exterior=(delta(totals)[:7]-dE[:,k,:7].sum(axis=0)).tolist())
        energy[tag]=dict(level=float(level),times=ends.tolist(),relative=speed.tolist(),
            excess=float((speed[1]/speed[0])**2-1) if speed[0] else None,
            dK_per_reduced=float(dK),dK=float(dK*reduced),translational=trans.tolist(),
            dEP=delta(totals)[:2].tolist(),global_residual=delta(changes).tolist(),regions=budget)
    geometry = {}
    for width in (16,32):
        geometry["far_b_"+str(width)] = clocks(t,ref[:,0],gap,width)
        if mode=="off":
            geometry["known_"+str(width)] = clocks(t,np.log(np.cosh(t/384)),gap,width)
    if len(cl)>128*hz:
        phase = -np.unwrap(np.asarray(cl)[:,1])
        valid = np.flatnonzero((np.diff(phase)<=0)|(np.diff(phase)>=.8*np.pi))
        if len(valid):
            probe_status = "phase"
            phase = phase[:valid[0]+1]
        for width in (16,32):
            if len(phase)<4*width*hz+1:
                continue
            rate = savgol_filter(phase,2*width*hz+1,5,deriv=1,delta=1/hz)
            if np.min(rate)>0:
                geometry["clock_"+str(width)] = clocks(t[:len(rate)],np.log(rate/rate[0]),gap[:len(rate)],width)
    return dict(status=status,last=float(t[-1]),loss=loss,peak=float(max(gap)),probe=probe_status,
        minimum_clearance=float(min(np.min(abs((np.array(cl)[:,0:1]-positions[:len(cl)]+L/2)%L-L/2),axis=1))) if cl else None,
        masses=M.tolist(),drift=drift.tolist(),fractional=float(drift[0]/totals[0,0]),energy=energy,
        geometry=geometry,history=np.column_stack((t,gap,ref))[::hz*16].tolist(),
        wrap_excluded=bool(t[-1]+np.ptp(positions)+2*max(RADII)<L))


def reduce(rows,flags):
    panels = {}
    for k,v in rows.items():
        if "lost" in v:
            continue
        if v["loss"]>1.e-7 or v["fractional"]>.01 or v["status"] in ("dispersion","speed"):
            flags.append(k+" accuracy")
        u = v["energy"].get("fixed")
        if u:
            panels[k] = dict(ratio=u["excess"],per_mass=u["dK_per_reduced"],dK=u["dK"],
                total=u["global_residual"],e_error={j:max(abs(x[0]) for x in d["residual"])
                    for j,d in u["regions"].items()},wrap_excluded=v["wrap_excluded"])
    return dict(panels=panels)


if __name__=="__main__":
    scheduled.study("turn-flux","turn_flux",{k:sha(scheduled.AREA/k) for k in (
        "turn_reverse.py","reference_array.py","turn_pairs.py","ring_escape.py","passage.py",
        "scale_release.py","second_scale.py","field_fall.py","carrier.py")},trial,reduce,protocol=r.PROTOCOL)
