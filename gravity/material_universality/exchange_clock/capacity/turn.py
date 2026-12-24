"""Interchange the incoming channels, transpose their ray families and read both exits."""
import sys
import unittest

import numpy as np
from rip_queue.science import evidence, verdict
from . import carry as c


def gate(args, i, j, cfg):
    p, q, t, s, group, order, bound = args
    du, dv = cfg["edges"]
    r, l = cfg["units"]
    ratio = r[:, j, 1:]/l[:, i, 1:]
    # Compare spacings once at this crossing. The equality branch stays left-first.
    above = du[:, i] > dv[:, j]
    below = du[:, i] < dv[:, j]
    mask = np.broadcast_to(order, ratio.shape).copy()
    mask[:, :, 3:, 0, 0, 0] = np.stack((above, below, above, above, below), axis=2)
    return c.shear(p, q, t, s, group, mask, bound, ratio)


CONFIG = dict(c.BASE, name="turn", reps=16, seed=71131, gate=gate,
          rules=(("reference",0),("rounded",0),("left",0),("left",2),("right",0),
                 ("larger",0),("smaller",0),("larger",2),("binary-large",0),("binary-small",0)))


def pair(u, v, d, cfg):
    scale, group = c.scales(cfg)
    def units(grid):
        gain = 1/(8*np.sqrt(np.diff(grid, axis=1)))
        binary = np.exp2(np.floor(np.log2(gain)))
        return np.stack([np.ones_like(gain)]*7+[binary]*2,axis=-1)[...,None,None,None]
    r, l = units(v), units(u)
    a, b = c.inputs(u, v, d, dict(cfg,units=(r,l)))
    def leg(u, v, a, b, ur, ul):
        conf = dict(cfg, units=(ur,ul), edges=c.coefficients(u, v, cfg))
        x, y, wraps = c.run(u, v, a, b, conf)
        back, other, _ = c.run(u, v, x, y, conf, True)
        if not (np.array_equal(a[:, :, 2:], back[:, :, 2:]) and
                np.array_equal(b[:, :, 2:], other[:, :, 2:])):
            raise ValueError("lost an input")
        def read(p, units, high=False):
            z = p.copy()
            q = z[:, :, 1:]
            if high:
                q[:] = c.visible(q, group[:, :, 1:])
            q /= scale*units
            return z
        return (read(x,ur), read(y,ul), read(x,ur,True), read(y,ul,True),
                read(a,ur), read(b,ul), read(back,ur), read(other,ul), wraps)
    ordinary = leg(u,v,a,b,r,l)
    alt = leg(v,u,b,-a,l,r)
    turned = (-alt[1],alt[0],-alt[3],alt[2],-alt[5],alt[4],-alt[7],alt[6],alt[8])
    if not (np.array_equal(ordinary[4],turned[4]) and
            np.array_equal(ordinary[5],turned[5])):
        raise ValueError("input map")
    energy = c.energy
    def score(data):
        x,y,h,k,a,b,back,other,wraps = data
        e = energy(a,b)
        def aperture(z,grid):
            ix = 15*(grid.shape[1]-1)//16
            step = np.sqrt(np.diff(grid,axis=1)[:,ix:])[:, :, None, None, None]
            raw = z[:,ix:,...,2]
            return 16*(raw*step).sum(axis=1), 16*(raw*raw).sum(axis=1)
        signed,power = aperture(h,v)
        second,other_power = aperture(k,u)
        def defect(p):
            return p[...,0]-p[...,1]-p[...,2]
        def norm(p,q,ref=e):
            return (energy(p,q)/ref).max(axis=-1)
        flux = energy(x,y)/e-1
        if abs(flux[:,0]).max()>1.e-10:
            raise ValueError("reference flux")
        return dict(signal_error=norm(x-x[:,:,:1],y-y[:,:,:1],e[:,:1]),
                    visible_error=norm(h-x[:,:,:1],k-y[:,:,:1],e[:,:1]),
                    hidden=norm(h-x,k-y), activity=norm(x-a,y-b),
                    flux=flux[...,2],abs_flux=abs(flux).max(axis=-1),
                    visible_flux=abs(energy(h,k)/e-1).max(axis=-1),
                    rewind=norm(a-back,b-other), broken=energy(defect(x),defect(y))/e[...,2],
                    visible_broken=energy(defect(h),defect(k))/e[...,2], wraps=wraps,
                    signed=signed, coherent=signed**2, power=power, other=second,
                    other_power=other_power, other_coherent=second**2,
                    power_bias=power-power[:,:1],coherent_bias=signed**2-signed[:,:1]**2,
                    other_power_bias=other_power-other_power[:,:1],
                    other_coherent_bias=second**2-second[:,:1]**2)
    p,q = score(ordinary), score(turned)
    e = energy(*ordinary[4:6])
    out = dict(p)
    for k in ("signal_error","visible_error","hidden","abs_flux","visible_flux","rewind",
              "broken","visible_broken"):
        out[k] = np.maximum(p[k],q[k])
    out["wraps"] = p["wraps"]+q["wraps"]
    out["activity"] = np.minimum(p["activity"],q["activity"])
    for k in ("signed","other","power","other_power","coherent","other_coherent","flux"):
        out["turned_"+k] = q[k]
    out["relabel"] = np.maximum(abs(p["signed"]-q["signed"]),abs(p["other"]-q["other"]))
    out["swap"] = (energy(ordinary[0]-turned[0],ordinary[1]-turned[1])/e).max(axis=-1)
    if np.max(out["swap"][:,0])>1.e-23:
        raise ValueError("reference relabelling")
    return out


def trial(n,layout,offset,shard,cfg=CONFIG):
    batch = []
    for i in range(0,cfg["reps"],4):
        seeds = [[cfg["seed"],n,shard,j] for j in range(i,i+4)]
        batch.append(pair(*c.mesh(n,layout,seeds),offset/16,cfg))
    stats = {k:np.concatenate([r[k] for r in batch]) for k in batch[0]}
    for key in ("visible_error","abs_flux","visible_broken","swap"):
        z = stats[key]
        stats[key+"_delta"] = z-z[:,2:3]
    return dict(key=[n,layout,offset,shard], samples=cfg["reps"],
                moments={k:c.moments(z) for k,z in stats.items()})


if __name__ == "__main__":
    if sys.argv[1] == "reduce":
        from rip_queue.parallel_reductions import parents
        packets, hashes = parents("capacity-turn")
        evidence("readings", dict(c.reduce(packets, CONFIG), inputs=hashes))
    else:
        from . import test_turn
        suite = unittest.defaultTestLoader.loadTestsFromModule(test_turn)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise ValueError("interchange controls")
        n, layout, offset, shard = sys.argv[1:]
        evidence("carry", trial(int(n),layout,int(offset),int(shard)))
    verdict("diagnostic")
