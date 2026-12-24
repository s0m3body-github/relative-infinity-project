"""Passive Lorentz transformation of a marked experiment with finite signals."""
import sys
import unittest

import numpy as np
from rip_queue.science import evidence, verdict
from . import carry as c

H = (1., 2., .5, 4/3, .75)


def gate(args, i, j, cfg):
    p,q,t,s,group,order,bound = args
    du,dv = cfg["edges"]
    cu,cv = cfg["ratios"]
    ur,ul = cfg["units"]
    ratio = ur[:,j,1:]/ul[:,i,1:]
    mask = np.broadcast_to(order, ratio.shape).copy()
    h = cfg["h"]
    mask[:,:,5,0,0,0] = du[:,i]*h > dv[:,j]/h
    mask[:,:,6:,0,0,0] = (cu[:,i] > cv[:,j])[:,:,None]
    return c.shear(p,q,t,s,group,mask,bound,ratio)


CONFIG = dict(c.BASE, name="frames",reps=8,seed=78719,gate=gate,
          rules=(("reference",0),("rounded",0),("left",0),("marked",0),("inverse",0),
                 ("edge",0),("resolution",0),("compare",0),("ratio",0),("ratio",2)))


def frame(u,v,d,cfg,h):
    du,dv = c.coefficients(u,v,cfg)
    # Work in the original observer's units throughout. For u'=h u, v'=v/h,
    # both physical amplitudes transform by h^(-1/2). Multiply each proposed
    # encoding gain by this factor analytically before doing any rounding.
    def gain(grid,right):
        one = np.ones_like(grid)
        fixed = one/np.sqrt(h)
        inverse = 1/(16*np.sqrt(grid)*(1 if right else h))
        local = 1/np.sqrt(grid) if right else 4*np.sqrt(grid)
        sampling = local if right else grid.shape[1]*np.sqrt(grid)/8
        return np.stack([fixed,fixed,one,inverse,local]+[sampling]*4,
                        axis=-1)[...,None,None,None]
    def relative(edge):
        return edge/np.concatenate((edge[:,:1],edge[:,:-1]),axis=1)
    ur,ul = gain(dv,True),gain(du,False)
    cfg = dict(cfg,h=h,edges=(du,dv),ratios=(relative(du),relative(dv)),units=(ur,ul))
    a,b = c.inputs(u,v,d,cfg)
    x,y,wraps = c.run(u,v,a,b,cfg)
    back,other,_ = c.run(u,v,x,y,cfg,True)
    if not (np.array_equal(back[:,:,2:],a[:,:,2:]) and np.array_equal(other[:,:,2:],b[:,:,2:])):
        raise ValueError("inverse")
    scale,group = c.scales(cfg)
    def read(z,units,high=False):
        z = z.copy()
        q = z[:,:,1:]
        if high:
            q[:] = c.visible(q,group[:,:,1:])
        q /= scale*units
        return z
    r,l = read(x,ur,True),read(y,ul,True)
    x,y,a,b = read(x,ur),read(y,ul),read(a,ur),read(b,ul)
    e = c.energy(a,b)
    if e.min() <= 0:
        raise ValueError("null input")
    def norm(p,q,den=e):
        return (c.energy(p,q)/den).max(axis=-1)
    def defect(p):
        return p[...,0]-p[...,1]-p[...,2]
    def readout(z,edge):
        start = 15*edge.shape[1]//16
        window = z[:,start:,...,2]
        stride = np.sqrt(edge[:,start:])[:,:,None,None,None]
        return 16*(window*stride).sum(axis=1),16*(window**2).sum(axis=1)
    signed,power = readout(r,dv)
    second,other_power = readout(l,du)
    flux = c.energy(x,y)/e-1
    if abs(flux[:,0]).max()>1.e-10:
        raise ValueError("unrounded flux")
    stats = dict(signal_error=norm(x-x[:,:,:1],y-y[:,:,:1],e[:,:1]),
                 visible_error=norm(r-x[:,:,:1],l-y[:,:,:1],e[:,:1]),
                 hidden=norm(x-r,y-l), activity=norm(x-a,y-b),
                 flux=flux[...,2],abs_flux=abs(flux).max(axis=-1),
                 visible_flux=abs(c.energy(r,l)/e-1).max(axis=-1),
                 rewind=norm(a-read(back,ur),b-read(other,ul)),
                 broken=c.energy(defect(x),defect(y))/e[...,2],
                 visible_broken=c.energy(defect(r),defect(l))/e[...,2],
                 wraps=wraps,signed=signed,coherent=signed**2,power=power,other=second,
                 other_power=other_power,other_coherent=second**2,
                 power_bias=power-power[:,:1],coherent_bias=signed**2-signed[:,:1]**2)
    return r,l,e,stats


def experiment(u,v,d,cfg):
    r,l,e,base = frame(u,v,d,cfg,1.)
    out = dict(base)
    for h in H[1:]:
        x,y,_,data = frame(u,v,d,cfg,h)
        for key in ("signal_error","visible_error","hidden","abs_flux","visible_flux",
                    "rewind","broken","visible_broken"):
            out[key] = np.maximum(out[key],data[key])
        out["activity"] = np.minimum(out["activity"],data["activity"])
        out["wraps"] = out["wraps"]+data["wraps"]
        error = (c.energy(x-r,y-l)/e[:,:1]).max(axis=-1)
        out["boost"] = np.maximum(out.get("boost",0.),error)
        out[f"signed_{h}"] = data["signed"]-base["signed"]
        out[f"other_{h}"] = data["other"]-base["other"]
        for key in ("signed","other","power","other_power","coherent","other_coherent"):
            name = "aperture_shift" if key in ("signed","other") else "square_shift"
            out[name] = np.maximum(out.get(name,0.),abs(data[key]-base[key]))
    return out


def trial(n,layout,offset,shard,cfg=CONFIG):
    batch = []
    for i in range(0,cfg["reps"],4):
        seeds = [[cfg["seed"],n,shard,j] for j in range(i,i+4)]
        batch.append(experiment(*c.mesh(n,layout,seeds),offset/16,cfg))
    stats = {k:np.concatenate([r[k] for r in batch]) for k in batch[0]}
    for key in ("visible_error","abs_flux","visible_broken","boost"):
        z = stats[key]
        stats[key+"_delta"] = z-z[:,2:3]
    return dict(key=[n,layout,offset,shard], samples=cfg["reps"],
                moments={k:c.moments(z) for k,z in stats.items()})


if __name__ == "__main__":
    if sys.argv[1] == "reduce":
        from rip_queue.parallel_reductions import parents
        packets, hashes = parents("capacity-frames")
        evidence("readings", dict(c.reduce(packets, CONFIG), inputs=hashes, factors=H))
    else:
        from . import test_frames
        suite = unittest.defaultTestLoader.loadTestsFromModule(test_frames)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise ValueError("boost controls")
        n, layout, offset, shard = sys.argv[1:]
        evidence("carry", trial(int(n),layout,int(offset),int(shard)))
    verdict("diagnostic")
