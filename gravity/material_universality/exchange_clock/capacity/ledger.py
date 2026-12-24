"""Store the accumulated phase of a static potential on a finite cyclic counter."""
from itertools import product
import sys
import unittest

import numpy as np
from rip_queue.science import evidence, verdict
from . import clockfall as f

CONFIG = dict(name="ledger",kind="coin",sizes=(512,),bits=(16,24,28,32),
              depths=(6,12,18,22),masses=f.MASSES,laws=f.LAWS,shards=f.SHARDS)
RULES = ("reference","paired","circular","paid24","paid36","paid48","given48")
WIDTHS = np.array([24,36,48,48])
COSTS = np.array([0,0,0,6,9,12,0])


def mix(x,y,angle,reverse=False):
    # Outer rounding order is reversed on rewind. Works on two real
    # channels or on complex channels with independently rounded parts.
    t,s = np.tan(angle/2),np.sin(angle)
    def outer(z,last):
        v = np.rint(z)
        return np.rint(2*z)-v if last else v
    if reverse:
        t,s = -t,-s
    x = x+outer(t*y,reverse)
    y = y-np.rint(s*x)
    x = x+outer(t*y,not reverse)
    return x,y


def rotate(z,angle,reverse=False):
    # Multiply by exp(-i angle) through three integer shears.
    r,l = mix(z.real,z.imag,angle,reverse)
    return r+1j*l


def circular(x,y,plus,minus,reverse):
    # Integer lifting transform. The difference is twice the negative component.
    d = x-1j*y
    p = x-np.rint(d/2)
    p = rotate(p,plus,reverse)
    d = rotate(d,minus,reverse)
    x = p+np.rint(d/2)
    return x,1j*(d-x)


def setup(n,a,eps,law,origin,kind):
    j,g = np.arange(n)-n//2,2*eps/n
    target = np.arcsin(np.tan(a)*np.sinh(np.arctanh(.338)))
    k = (2*np.pi/n)*max(1,round(n*target/(2*np.pi)))
    levels = np.tile([a-f.GAP/2,a+f.GAP/2],9)
    b = np.repeat([0.,0.,0.,k,-k,k,k,-k,-k],2)
    phi = np.repeat([0.,eps,-eps,0.,0.,eps,-eps,eps,-eps],2)
    delta = f.work(levels,law)*phi
    angle = levels+(delta if kind=="coin" else 0.)
    omega = np.arccos(np.cos(angle)*np.cos(b))
    spin = np.stack((np.ones_like(b),
                     (np.exp(1j*(b-omega))-np.cos(angle))/np.sin(angle)),axis=1)
    spin /= np.linalg.norm(spin,axis=1)[:,None]
    clock = np.exp(1j*b[:,None]*j)[:,:,None]*spin[:,None,:]/np.sqrt(n)
    packet = np.where(abs(j)<n/8,np.cos(j*4*np.pi/n)**2,0.)
    packet = packet[:,None]*np.array([1.,-1j])/(np.sqrt(2)*np.linalg.norm(packet))
    # Multiply before stacking to keep identical phase preparation to clockfall.
    value = np.concatenate((clock,np.repeat(packet[None],3,axis=0)))*np.exp(1j*origin)
    alpha = np.r_[levels,a,a,a][:,None]
    field = np.concatenate((np.broadcast_to(delta[:,None],(18,n)),
                     f.work(a,law)*g*np.array([1.,-1.,0.])[:,None]*j))
    energy = omega+(delta if kind=="scalar" else 0.)
    return value,alpha,field,(energy[1::2]-energy[::2])/f.GAP


def trace(n,a,eps,law,bits,origin,kind,reverse=False):
    value,alpha,field,theory = setup(n,a,eps,law,origin,kind)
    ticks = n//4
    scalar = kind=="scalar"
    angle = alpha if scalar else alpha+field
    periods = 2.**WIDTHS
    delta = np.rint(field[...,None]*periods/(2*np.pi))
    step = delta*(2*np.pi/periods)
    # A phase counter is shared by the four real components of each field.
    # The uncharged 48-bit branch is a sensitivity control.
    scale = np.exp2(bits-COSTS)
    initial = np.repeat(value[:,:,None,:],len(RULES),axis=2)
    initial[:,:,1:] = np.rint(initial[:,:,1:]*scale[None,None,1:,None])
    limits = 8*scale[None,None,:,None]
    wraps = np.zeros(len(RULES),dtype=np.int64)
    def clip(x):
        for z in (x.real,x.imag):
            bad = (z>=limits)|(z< -limits)
            if bad.any():
                wraps[:] += bad.sum(axis=(0,1,3))
                z[:] = (z+limits)%(2*limits)-limits
    def phase(tick):
        # Equivalent to adding the constant integer delta at every tick.
        # Over these runs even the unreduced values fit in signed range.
        return (tick*delta)*(2*np.pi/periods)
    def decode(x,tick):
        z = x.copy()
        z[:,:,1:] /= scale[None,None,1:,None]
        z[:,:,3:] *= np.exp(-1j*phase(tick))[...,None]
        return z
    def coin(x,back):
        if not back:
            p,q = x[:,:,0,0],x[:,:,0,1]
            co,si = np.cos(angle),np.sin(angle)
            x[:,:,0,0],x[:,:,0,1] = co*p+si*q,co*q-si*p
            if scalar:
                x[:,:,0] *= np.exp(-1j*field)[...,None]
        if scalar and back:
            x[:,:,1] = rotate(x[:,:,1],field[...,None],True)
        x[:,:,1,0],x[:,:,1,1] = mix(x[:,:,1,0],x[:,:,1,1],angle,back)
        if scalar and not back:
            x[:,:,1] = rotate(x[:,:,1],field[...,None])
        x[:,:,2,0],x[:,:,2,1] = circular(x[:,:,2,0],x[:,:,2,1],alpha+field,
                                    -alpha+(field if scalar else -field),back)
        base = alpha[...,None]
        x[:,:,3:,0],x[:,:,3:,1] = circular(x[:,:,3:,0],x[:,:,3:,1],base,
                                        -base if scalar else -base-2*step,back)

    def transfer(x,tick,back):
        # Only the packets see differences between adjacent potentials.
        ph = phase(tick)[18:]
        for spin,sign in enumerate((1,-1)):
            dest = x[:,:,:,spin]
            if not back:
                dest[:] = np.roll(dest,sign,axis=1)
            q = dest[18:,:,3:]
            q[:] = rotate(q,np.roll(ph,sign,axis=1)-ph,back)
            if back:
                dest[:] = np.roll(dest,-sign,axis=1)
    x = initial.copy()
    gauge = 0.
    alt = value.copy()
    for tick in range(1,ticks+1):
        coin(x,False)
        transfer(x,tick,False)
        clip(x)
        if tick==1:
            z = decode(x,1)[18:]
            phase_one = (np.conj(z)*np.roll(z,-1,axis=1)).sum(axis=(1,3))
            impulse = np.angle(phase_one)
        if reverse:
            # Independent floating implementation in the rotating basis.
            p = (alt[:,:,0]+1j*alt[:,:,1])/2*np.exp(-1j*alpha)
            q = (alt[:,:,0]-1j*alt[:,:,1])/2*np.exp(1j*(alpha+(0 if scalar else 2*field)))
            alt = np.stack((p+q,1j*(q-p)),axis=-1)
            for spin,sign in enumerate((1,-1)):
                alt[:,:,spin] = np.roll(alt[:,:,spin],sign,axis=1)*np.exp(
                     1j*tick*(field-np.roll(field,sign,axis=1)))
            gauge = max(gauge,float(np.max(abs(alt*np.exp(-1j*tick*field)[...,None]-x[:,:,0]))))
    z = decode(x,ticks)
    if reverse:
        for tick in reversed(range(1,ticks+1)):
            transfer(x,tick,True)
            coin(x,True)
            clip(x)
        np.testing.assert_array_equal(x[:,:,1:],initial[:,:,1:])
    return readings(n,a,eps,decode(initial,0),z,phase_one,wraps,theory,origin,gauge)


def readings(n,a,eps,start,z,phase_one,wraps,theory,origin,gauge):
    ticks = n//4
    impulse = np.angle(phase_one)
    def beat(z):
        return (z[:18:2]*np.conj(z[1:18:2])).sum(axis=(1,3))
    oi,of = beat(start),beat(z)
    rate = np.angle(of*np.conj(oi))/(ticks*f.GAP)
    analytic = float(abs(rate[:,0]-theory).max())
    if analytic>1.e-10:
        raise ValueError("unrounded clock")
    density = (abs(z)**2).sum(axis=-1)
    total = density.sum(axis=1)
    den = total[18:]
    j = np.arange(n)-n//2
    pos = (density[18:]*j[None,:,None]).sum(axis=1)/np.where(den>0,den,1)
    invalid = ((abs(oi*of).min(axis=0)==0)|(abs(phase_one).min(axis=0)==0)|
               (den.min(axis=0)==0))
    g = 2*eps/n
    values = dict(rest=rate[0],lift=(rate[1]-rate[2])/(2*eps),
          motion=(rate[3]+rate[4])/2,asymmetry=rate[3]-rate[4],
          moving_lift=((rate[5]-rate[6])+(rate[7]-rate[8]))/(4*eps),
          moving_odd=((rate[5]-rate[6])-(rate[7]-rate[8]))/(2*eps),
          fall=-(pos[0]-pos[1])/(g*ticks*ticks),drift=pos[2],
          first=-(impulse[0]-impulse[1])/(2*g*a),
          norm=abs(total-1).max(axis=0),contrast=abs(of).min(axis=0),
          invalid=invalid,wraps=wraps)
    return dict(values={k:q.tolist() for k,q in values.items()},analytic=analytic,
                gauge=gauge,origin=origin)


def trial(m,d,law,bits,shard,cfg):
    phases = [(i*len(cfg["shards"])+shard)*np.pi/(6*len(cfg["shards"])) for i in range(3)]
    run = cfg.get("trace",trace)
    return dict(key=[m,d,law,bits,shard],grids={
        str(n):[run(n,m/1000,2.**-d,law,bits,phase,cfg["kind"]) for phase in phases]
        for n in cfg["sizes"]})


def reduce(packets,cfg):
    todo = set(product(cfg["masses"],cfg["depths"],cfg["laws"],cfg["bits"],cfg["shards"]))
    groups = {}
    for p,files in packets:
        a = files["ledger.json"]
        key = tuple(p[k] for k in ("mrad","depth","law","bits","shard"))
        if key not in todo or key!=tuple(a["key"]):
            raise ValueError("unexpected setting")
        todo.remove(key)
        for n in cfg["sizes"]:
            groups.setdefault(key[:4]+(n,),[]).extend(a["grids"][str(n)])
    if todo:
        raise ValueError("incomplete")
    rows,summary = {},{}
    for key,group in sorted(groups.items()):
        group.sort(key=lambda v:v["origin"])
        if len(set(d["origin"] for d in group))!=3*len(cfg["shards"]):
            raise ValueError("phase grid")
        row = dict(analytic=max(g["analytic"] for g in group))
        for name in group[0]["values"]:
            z = np.array([g["values"][name] for g in group],float)
            row[name] = dict(mean=z.mean(axis=0).tolist(),spread=np.ptp(z,axis=0).tolist(),
                     lo=z.min(axis=0).tolist(),hi=z.max(axis=0).tolist(),
                     error=abs(z-z[:,:1]).max(axis=0).tolist())
        rows["/".join(map(str,key))] = row
        _,depth,_,bits,n = key
        tab = summary.setdefault(f"{depth}/{bits}/{n}",{})
        for name in ("lift","moving_lift","fall","motion","first","norm"):
            tab[name] = np.maximum(row[name]["error"],tab.get(name,0.)).tolist()
        for name in ("lift","moving_lift","fall"):
            label = name+"_nonpositive"
            tab[label] = (np.array(tab.get(label,0),int)+(np.array(row[name]["lo"])<=0)).tolist()
        for name in ("wraps","invalid"):
            tab[name] = np.maximum(row[name]["hi"],tab.get(name,0.)).tolist()
    return dict(rows=rows,summary=summary,rules=cfg.get("rules",RULES),gap=f.GAP,kind=cfg["kind"])


def main(cfg,tests):
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes = parents("capacity-"+cfg["name"])
        evidence("readings",dict(reduce(packets,cfg),inputs=hashes))
    else:
        suite = unittest.defaultTestLoader.loadTestsFromModule(tests)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise ValueError("clock checks")
        m,d,law,b,j = sys.argv[1:]
        evidence("ledger",trial(int(m),int(d),law,int(b),int(j),cfg))
    verdict("diagnostic")


if __name__=="__main__":
    from . import test_ledger
    main(CONFIG,test_ledger)
