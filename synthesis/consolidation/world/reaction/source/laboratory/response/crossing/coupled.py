"""Correlate the velocity, moving beam, pulse history and finite gravitational phase."""
from itertools import product
import numpy as np
from ...selection import pulse
from . import cloud, common as c, steer

p = c.p
FILES = ("coupled.py","test_coupled.py","coupled.md","cloud.py","steer.py",
         "../../selection/pulse.py","../../selection/bounds.py")
SEQUENCES = {"copy":("nominal",0.,"mid"),"main":("nominal",.001,"mid"),
             "ramp":("brake",.001,"half"),"delay":("coast",.0025,"late"),
             "fast":("fixed",.0005,"quick"),"start":("nominal",.001,"early")}
ORIGINS = ("axis","high","low","front","rear")
BEAMS = {"plane":(np.inf,0.),"central":(.020,0.),"offset":(.020,.005),"tight":(.010,-.005)}
METHOD = {"low":(4,10,26,512,64),"fine":(6,16,56,2048,128)}
KINDS = ("launch","focus","long","drift")
SEEDS = (3901,4211)
PARTS = ["tests","pilot",*("_".join(v) for v in product(SEQUENCES,ORIGINS,KINDS,
                                                         map(str,SEEDS),METHOD)
                             if v[0]!="copy")]


def propagate(v,area,width,steps):
    dt = 12*width*1.e-6/(np.sqrt(8*np.log(2))*steps)
    x = 12*(np.arange(steps)+.5)/steps-6
    envelope = np.exp(-x*x/2)
    d = p.K*v
    a,b = np.ones_like(v,complex),np.zeros_like(v,complex)
    for f in envelope/envelope.sum():
        omega = area*(f/dt)
        r = np.hypot(d,omega)
        s = .5*dt*np.sinc(r*dt/(2*np.pi))
        u = np.cos(.5*dt*r)+1j*s*d
        t = -1j*s*omega
        a,b = u*a+t*b,t*a+u.conj()*b
    return a*np.exp(-.5j*d*dt*steps),b


def beam(initial,velocity,spacing,steps,name,bias):
    radius,offset = BEAMS[name]
    v = velocity[:,2]-bias*.001
    def transition(t,width,scale=1.):
        x,y = (initial[:,:2]+t*velocity[:,:2]).T
        area = np.pi*scale*np.exp(-2*((x-offset)**2+y*y)/radius**2)
        return propagate(v,area,width,steps)
    a,b = transition(0.,30,.5)
    _,m = transition(p.T,60)
    e,f = transition(2*p.T,30,.5)
    # Opposite input ports and one common slow exit after the final splitter.
    A = np.column_stack((a.conj(),b))*(-m.conj()*e)[:,None]
    B = np.column_stack((-b.conj(),a))*(-f.conj()*m)[:,None]
    lines = {}
    for i in range(1,26):
        t = i*spacing
        up = transition(t,60)[1]
        back = transition(p.T-t,60)[1]
        other = transition(p.T+t,60)[1]
        last = transition(2*p.T-t,60)[1]
        A *= (-up*back.conj())[:,None]
        B *= (-other*last.conj())[:,None]
        if i in (1,25):
            lines[2*i+2] = 4*A*B.conj()
    hold = np.ones(len(v))
    for j in range(27):
        hold *= abs(transition(-(j+.5)*spacing,60)[1])**2
    return lines,dict(train=np.ones(len(v)),brake=hold,
                      pair=hold*abs(transition(-.38,200)[1])**4,
                      single=hold*abs(transition(-.38,300)[1])**2)


def gravity(sequence,position,kind,seed,method):
    clock,s,mode = SEQUENCES[sequence]
    r,a,panels,n,_ = method
    t,w,track,_,sep = steer.flight(clock,s,mode,panels)
    u,v,mass = cloud.source(r,a)
    start,velocity = cloud.launches(kind,n,seed)
    relative = start+np.array(cloud.ORIGIN[position])*.001
    raw = np.empty((n,2,6,3))
    step = max(1,600000//(len(t)*len(u)))
    for i in range(0,n,step):
        sl = slice(i,i+step)
        x,y,z = (relative[sl,:,None]+velocity[sl,:,None]*t).transpose(1,0,2)
        r2 = (x[...,None]-u)**2+(y[...,None]-v)**2
        for h,j,k in product(range(6),range(2),range(3)):
            hi,lo = track[h,k]-j*sep
            raw[sl,j,h,k] = (cloud.potential(r2,z+hi,mass)-cloud.potential(r2,z+lo,mass))@w
    return raw,start,velocity


def read(exp_phase,on,off):
    dark = off.mean(axis=0)
    light = np.einsum("njhk,njk->jhk",exp_phase,on)/len(on)
    coherence = float(min(abs(dark).min(),abs(light).min()))
    if coherence<1.e-10:
        return None,coherence
    change = np.angle(light/dark[:,None,:])
    return (change[0]-change[1])*c.SCALE,coherence


def compare_optics(raw,start,velocity,spacing,steps,beams,biases):
    mask = np.exp(-.5*np.sum((start[:,:2]+velocity[:,:2]*2*p.T)**2,axis=1)/.00175**2)
    signal = np.exp(1j*raw)
    readings = {}
    for name in beams:
        waves = {}
        for bias in biases:
            line,prep = beam(start,velocity,spacing,steps,name,bias)
            weights = np.stack((line[52],line[4],line[4]),axis=2)
            waves[bias] = {design:weights*g[:,None,None] for design,g in prep.items()}
        for bias in biases:
            for design,weights in waves[bias].items():
                for label,gate in (("open",1.),("image",mask[:,None,None])):
                    on = weights*gate
                    for mode in (("common","near") if bias else ("common",)):
                        off = on.copy()
                        if mode=="near":
                            off[:,0] = (waves[0][design]*gate)[:,0]
                        f,coherence = read(signal,on,off)
                        key = f"{name}/{bias}/{design}/{label}/{mode}"
                        readings[key] = dict(phase=f.tolist() if f is not None else None,
                            coherence=coherence,flux=abs(on).mean(axis=0)[:,[0,1]].tolist())
    return readings


def trial(k):
    if k=="tests":
        return c.tests("coupled")
    if k=="pilot":
        args = ("main","axis","launch",17,(4,10,24,64,32))
        raw,start,v = gravity(*args)
        return dict(readings=compare_optics(raw,start,v,.001,32,("central",),(0,.1)))
    seq,x,kind,seed,grid = k.split("_")
    method = METHOD[grid]
    raw,start,v = gravity(seq,x,kind,int(seed),method)
    return dict(unfiltered=cloud.detect(raw,np.ones((len(v),2))).tolist(),
                readings=compare_optics(raw,start,v,SEQUENCES[seq][1],method[-1],BEAMS,
                                        (0,-2,2,-.1,.1)))


def reduce(rows):
    test = rows.pop("tests")
    pilot = rows.pop("pilot")
    results = {}
    winners = {}
    for seq,x,kind in product(list(SEQUENCES)[1:],ORIGINS,KINDS):
        tag = "_".join((seq,x,kind))
        sets = [rows[f"{tag}_{seed}_{m}"]["readings"] for m in METHOD for seed in SEEDS]
        scores = []
        unresolved = []
        for gate in sets[0]:
            values = [q[gate] for q in sets]
            if any(v["phase"] is None for v in values):
                unresolved.append(gate)
                continue
            a,b,u,v = np.array([z["phase"] for z in values])
            f = (u+v)/2
            s = c.score(f)
            coh = min(z["coherence"] for z in values)
            change = float(max(abs(u-v).max(),abs(f-(a+b)/2).max()))
            score = dict(job=tag,gate=gate,worst=s["worst"],all=s["all"],upper=s["pull"][21],
                         switch=s["switch"][8],minimum=coh,variation=change)
            scores.append(score)
            name,bias,design,mask,mode = gate.split("/")
            labels = [mode,design,name,mask,"any"]
            if float(bias)==0:
                labels.append("centred")
            if coh>=.01 and change<=.001:
                labels.append("resolved/"+mode)
                if float(bias)==0:
                    labels.append("resolved/centred")
            for label,goal in product(labels,("worst","all","switch")):
                key = label+"/"+goal
                if key not in winners or abs(winners[key][goal])>abs(score[goal]):
                    winners[key] = dict(**score,detail=s)
        results[tag] = dict(unresolved=unresolved,compared=len(scores),
            preserves=sum(q["worst"]<=2 for q in scores),
            stable=sum(q["worst"]<=2 and q["variation"]<=.001 and q["minimum"]>=.01 for q in scores),
            largest_change=max((q["variation"] for q in scores),default=None),
            best=min(scores,key=lambda q:q["worst"],default=None))
    return dict(tests=test,pilot=pilot,settings=results,winners=winners,
                flags=[k for k,q in results.items() if not q["compared"]])


if __name__=="__main__":
    c.dispatch("world-coupled",PARTS,FILES,trial,reduce)
