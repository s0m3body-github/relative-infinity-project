"""Compare paired shears with equally encoded direct rotations on crossed preparations."""
from itertools import product
import sys
import unittest

import numpy as np
from rip_queue.science import evidence, verdict
from . import carry as c

CONFIG = dict(c.BASE,name="coupled",seed=88431,reps=8,
              encodings=("local","count","marked"),debits=(1,1,1))
FACTORS = (.5,2.,.75,4/3)


def names(cfg):
    return ["reference","direct","left"]+[k+"-"+r for k in cfg["encodings"]
                                          for r in ("direct","pair")]


def response(step,h,key):
    if key=="local":
        return 4.
    if key=="count":
        return step.shape[1]/8
    if key=="marked":
        return h/(8*step)
    raise ValueError(key)


def setup(u,v,h,cfg):
    du,dv = c.coefficients(u,v,cfg)
    raw = np.ones_like(du)/np.sqrt(h[:,None])
    r0 = np.ones_like(dv)/np.sqrt(h[:,None])
    r,l = [r0,r0],[raw,raw]
    # Inputs and outputs are in apparatus units. For tagged messages
    # simplify the transformed gains symbolically before quantization.
    shares = [1.,1.]
    for key,cost in zip(cfg["encodings"],cfg["debits"],strict=True):
        paid = 2.**(-cost)
        ru,lu = cfg.get("gains",gains)(du,dv,key)
        r.extend([paid*ru]*2)
        l.extend([paid*lu]*2)
        shares.extend([paid]*2)
    units = tuple(np.stack(x,axis=2)[...,None,None,None] for x in (r,l))
    return dict(cfg,units=units,range=np.array(shares)[None,None,:,None,None,None],
                rules=tuple((tag,0) for tag in names(cfg)),gate=gate)


def gains(du,dv,key):
    return 1/np.sqrt(dv),np.sqrt(du)*response(du,1.,key)


def gate(args,i,j,cfg):
    x,y,t,s,group,order,bound = args
    # Against the historical fixed left-first raw-unit control.
    a,b,w = c.shear(x[:,:,:1],y[:,:,:1],t,s,1.,False,bound[:,:,:1])
    rx,ly = cfg["units"]
    if cfg["turned"]:
        # Scalar on second channel, derivative on first. Orientation is signed.
        p,q = -y[:,:,1:],x[:,:,1:]
        ratio = rx[:,i,2::2]/ly[:,j,2::2]
    else:
        p,q = x[:,:,1:],y[:,:,1:]
        ratio = rx[:,j,2::2]/ly[:,i,2::2]
    tc,sc,co = t*ratio,s/ratio,(1-t*t)/(1+t*t)
    limit = bound[:,:,1::2]
    p,q = p.copy(),q.copy()
    count = np.zeros_like(p)
    def advance(z,sl):
        bad = (z>=limit)|(z< -limit)
        if bad.any():
            count[:,:,sl] += bad
            z = c.wrap(z,limit)
        return z
    direct,pair = slice(None,None,2),slice(1,None,2)
    r,l = p[:,:,direct],q[:,:,direct]
    if "coefficients" in cfg:
        tc,sc,co,gain = cfg["coefficients"](i,j,t.flat[0]<0,cfg)
    else:
        gain = sc*ratio**2
    p[:,:,direct],q[:,:,direct] = (advance(np.rint(co*r+gain*l),direct),
                                  advance(np.rint(co*l-sc*r),direct))
    r,l = p[:,:,pair],q[:,:,pair]
    reverse = bool(t.flat[0]<0)
    def inc(z,last):
        if "increment" in cfg:
            return cfg["increment"](z,last)
        v = np.rint(z)
        return np.rint(2*z)-v if last else v
    r = advance(r+inc(tc*l,reverse),pair)
    l = advance(l-np.rint(sc*r),pair)
    r = advance(r+inc(tc*l,not reverse),pair)
    p[:,:,pair],q[:,:,pair] = r,l
    if cfg["turned"]:
        p,q = q,-p
    def cat(first,tail):
        return np.concatenate((first,tail),axis=2)
    return cat(a,p),cat(b,q),cat(np.broadcast_to(w,a.shape),count)


def leg(u,v,d,h,turned,cfg):
    cfg = setup(u,v,h,cfg)
    cfg["turned"] = turned
    cfg["edges"] = c.coefficients(u,v,cfg)
    a,b = c.inputs(u,v,d,cfg)
    def march(x,y,back):
        if not turned:
            return c.run(u,v,x,y,cfg,back)
        f,g,w = c.run(v,u,y,-x,cfg,back)
        return -g,f,w
    x,y,wraps = march(a,b,False)
    r,l,backwraps = march(x,y,True)
    # A signed word with its most negative value cannot be negated in place.
    # The orientation sign above is a coordinate convention on the same word.
    if not (np.array_equal(r[:,:,2::2],a[:,:,2::2]) and
            np.array_equal(l[:,:,2::2],b[:,:,2::2])):
        raise ValueError("non-invertible shear")
    scale,_ = c.scales(cfg)
    def decode(z,units):
        z[:,:,1:] /= scale*units
        return z
    a,b,x,y,r,l = map(decode,(a,b,x,y,r,l),cfg["units"]*3)
    e = c.energy(a,b)
    if e.min()<=0:
        raise ValueError("missing input")
    def rel(f,g,base=e):
        return (c.energy(f,g)/base).max(axis=-1)
    def defect(f):
        return f[...,0]-f[...,1]-f[...,2]
    def aperture(f,steps):
        k = steps.shape[1]*15//16
        window = f[:,k:,...,2]
        z = np.sqrt(steps[:,k:])[:,:,None,None,None]
        return 16*(window*z).sum(axis=1),16*(window**2).sum(axis=1)
    signed,power = aperture(x,np.diff(v,axis=1))
    other,opower = aperture(y,np.diff(u,axis=1))
    flux = c.energy(x,y)/e-1
    if np.max(abs(flux[:,0]))>1.e-10:
        raise ValueError("reference flux")
    scores = dict(signal_error=rel(x-x[:,:,:1],y-y[:,:,:1],e[:,:1]),
                  activity=(c.energy(x-a,y-b)/e).min(axis=-1),
                  frozen=(c.energy(x-a,y-b)==0).any(axis=-1).astype(float),
                  rewind=rel(a-r,b-l),wraps=wraps+backwraps,
                  broken=c.energy(defect(x),defect(y))/e[...,2],
                  flux=flux[...,2],abs_flux=abs(flux).max(axis=-1),
                  signed=signed,other=other,power=power,other_power=opower,
                  coherent=signed**2,other_coherent=other**2)
    return x,y,e[:,:1],scores


def cross(u,v,d,cfg):
    h = np.resize(FACTORS,len(u))
    x,y,e,base = leg(u,v,d,np.ones_like(h),False,cfg)
    out = dict(base)
    keys = ("signed","other","power","other_power","coherent","other_coherent")
    out["bias"] = np.maximum.reduce([abs(base[k]-base[k][:,:1]) for k in keys])
    for name,boost,turned in (("turn",False,True),("frame",True,False),("joint",True,True)):
        f,g,_,z = leg(u,v,d,h if boost else np.ones_like(h),turned,cfg)
        out[name] = (c.energy(f-x,g-y)/e).max(axis=-1)
        for key in ("signal_error","rewind","abs_flux","broken","frozen"):
            out[key] = np.maximum(out[key],z[key])
        out["activity"] = np.minimum(out["activity"],z["activity"])
        out["wraps"] = out["wraps"]+z["wraps"]
        for key in keys:
            kind = "signed_shift" if key in keys[:2] else "square_shift"
            out[kind] = np.maximum(out.get(kind,0.),abs(z[key]-base[key]))
            out["bias"] = np.maximum(out["bias"],abs(z[key]-z[key][:,:1]))
    for key in ("signal_error","abs_flux","broken"):
        delta = np.zeros_like(out[key])
        delta[:,4::2] = out[key][:,4::2]-out[key][:,3::2]
        out[key+"_delta"] = delta
    return out


def trial(n,layout,offset,shard,cfg):
    batches = []
    for lo in range(0,cfg["reps"],4):
        seeds = [[cfg["seed"],n,shard,j] for j in range(lo,lo+4)]
        batches.append(cross(*c.mesh(n,layout,seeds),offset/16,cfg))
    return dict(key=[n,layout,offset,shard],count=cfg["reps"],moments={
        k:c.moments(np.concatenate([b[k] for b in batches])) for k in batches[0]})


def review(rows,cfg):
    parts = dict(train=[],offset=[],fine=[])
    for key in sorted(rows):
        n,layout,d = key.split("/")
        parts["fine" if int(n)>=256 else "offset" if int(d)==8 else "train"].append(key)
    out = {}
    for i,bits in enumerate(cfg["bits"]):
        def card(keys,j):
            def values(k,moment="mean"):
                return np.array([rows[key][k][moment][j][i] for key in keys])
            z = values("signal_error")
            loc = np.unravel_index(z.argmax(),z.shape)
            worst = {k:float(values(k).max()) for k in ("abs_flux","broken","rewind","wraps",
                "turn","frame","joint","signed_shift","square_shift","bias","frozen")}
            diff = values("signal_error_delta")
            return dict(rms=float(np.sqrt(z.max())),location=[keys[loc[0]],int(loc[1])],
                        vs_matched_at_peak=[float(diff[loc]),float(values("signal_error_delta","se")[loc])],
                        better_groups=int((diff<0).sum()),worse_groups=int((diff>0).sum()),**worst)
        cards = [{name:card(keys,j) for name,keys in parts.items()} for j in range(len(names(cfg)))]
        def valid(a):
            return all(a[k]==0 for k in ("wraps","rewind","frozen","signed_shift","square_shift"))
        eligible = [j for j in range(4,len(cards),2) if valid(cards[j]["train"])
                    and cfg["encodings"][(j-4)//2]!="given"]
        pick = min(eligible,key=lambda j:cards[j]["train"]["rms"],default=None)
        beats = lambda j:pick is not None and all(valid(cards[pick][g]) and
              cards[pick][g]["rms"]<cards[j][g]["rms"] for g in ("fine","offset"))
        out[str(bits)] = dict(cards=cards,pick=pick,beats_left=beats(2),
                              beats_matched=beats(pick-1) if pick is not None else False)
    return out


def reduce(packets,cfg):
    todo = set(product(cfg["sizes"],cfg["layouts"],cfg["offsets"],range(cfg["shards"])))
    groups = {}
    for p,files in packets:
        a = files["cross.json"]
        key = tuple(p[k] for k in ("n","layout","offset","shard"))
        if key not in todo or key!=tuple(a["key"]) or a["count"]!=cfg["reps"]:
            raise ValueError("unexpected inputs")
        todo.remove(key)
        groups.setdefault(key[:3],{})[key[3]] = a["moments"]
    if todo:
        raise ValueError("incomplete")
    rows = {}
    count = cfg["reps"]*cfg["shards"]
    for key,data in sorted(groups.items()):
        rows["/".join(map(str,key))] = {k:c.collect([data[j][k] for j in sorted(data)],count)
                                       for k in data[0]}
    return dict(rows=rows,summary=review(rows,cfg),rules=names(cfg),samples=count,
                factors=FACTORS,debits=cfg["debits"],modes=c.MODES.tolist(),bits=cfg["bits"])


def main(cfg,tests):
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes = parents("capacity-"+cfg["name"])
        evidence("readings",dict(reduce(packets,cfg),inputs=hashes))
    else:
        suite = unittest.defaultTestLoader.loadTestsFromModule(tests)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise ValueError("crossing tests")
        n,layout,offset,shard = sys.argv[1:]
        evidence("cross",trial(int(n),layout,int(offset),int(shard),cfg))
    verdict("diagnostic")


if __name__=="__main__":
    from . import test_coupled
    main(CONFIG,test_coupled)
