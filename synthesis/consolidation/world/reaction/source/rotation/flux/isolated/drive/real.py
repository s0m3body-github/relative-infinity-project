"""Actuator reaction from the ten actual staggered fields in the unit box."""
import numpy as np
from . import smooth as d
from ... import adjusted

s = d.s
M,W = d.M,d.W
wedge = s.r.wedge


def trace(body,meter,samples,dt):
    # q and v vanish at the outside half steps. The first and last applied
    # forces can do work, so neither command may be dropped.
    n = meter.n
    now = np.zeros((10,n,n,n))
    old = now
    I = M*np.eye(2)-body.contact-body.C1
    Q = np.pad(samples,((1,1),(0,0)))
    increments = []
    for j in range(1,len(Q)-1):
        q = Q[j]
        u,v = (q-Q[j-1])/dt,(Q[j+1]-q)/dt
        acc = (v-u)/dt
        lap,rot,spin = meter.fields(now)
        a,b,g = body.project(now)
        # Issue q itself, including the prescribed acceleration for the stress.
        other = 2*now-old-dt**2*lap
        local = other[body.box]
        for sl,op,z in zip((slice(0,1),slice(1,4),slice(4,10)),body.patterns,(q,-u,acc)):
            local[sl] += dt**2*np.einsum("i,i...->...",z,op)
        bnext = body.project(other)[1]
        reaction = a+(bnext-b)/dt-body.project(lap)[2]
        force = I@acc+M*W**2*q+body.C0@q-reaction
        work = .5*dt*force@(u+v)/(M*W**2)
        def rotate(x):
            h,k,l = body.project(x)
            return q@h-u@k+acc@l
        source = wedge(q,a)-wedge(u,b)+wedge(acc,g)
        static = -wedge(q,body.C0@q)-wedge(u,body.C1@u)
        scale = dt/(M*W)
        increments.append([work,scale*wedge(q,force),scale*source,scale*static,
                           scale*rotate(rot),scale*rotate(spin)])
        old,now = now,other
    energy = ((now-old)/dt)**2+now*lap
    final = .5*body.norm*(s.current.METRIC@energy.reshape(10,-1).sum(axis=1))/(M*W**2)
    all_ticks = np.cumsum(increments,axis=0)
    out = all_ticks[-1].tolist()
    out.extend([float(final),s.l.peak(all_ticks[:,4])])
    return out


def run(key):
    site,wid,shape,pl,axis,step,tag,kind,rule = key.split("-")
    n,w = int(site),int(wid)
    dt = 1/(n*s.c.TIMES[step])
    f = d.profiles(n,step)[tag]
    basis,h = s.l.tensors(axis)
    body = s.r.Source(n,w,shape,pl,basis,np.zeros(2))
    if kind=="fixed":
        fixed = d.study.release.STATIC["rows"][f"{n}-{w}-{shape}-{pl}-{axis}"]["0"]
        body.C0,body.C1 = np.asarray(fixed["C0"]),np.asarray(fixed["C1"])
    meter = adjusted.Extended(n,axis,"four") if rule=="adjusted" else s.current.Meter(n,axis,rule)
    reference = d.spectrum(n,step,w,shape,pl,n)[tag]
    e = np.array([1.,-1. if kind=="mirror" else 1.])/np.sqrt(2.)
    a,b = reference[0]/(M*W**2)
    predicted = h*a+(1-h)*b
    errors,rows = {},{}
    def record(label,samples):
        row = trace(body,meter,samples,dt)
        rows[label] = row
        def verify(tag,value):
            errors[tag] = max(errors.get(tag,0.),float(abs(value)))
        verify("energy",row[0]-row[6])
        verify("balance",sum(row[1:5]))
        verify("without_meter",sum(row[1:4]))
        verify("peak_meter",row[7])
        return row
    if kind=="control":
        for i,k in enumerate(("first","second")):
            result = record(k,np.outer(f,np.eye(2)[i]))
            errors[k] = abs(result[0]-float(predicted[i]))
        errors["principal"] = max(abs(v[1]) for v in rows.values())
    else:
        for sign,k in ((1,"same"),(-1,"opposite")):
            record(k,np.outer(np.r_[f[:-1],sign*f],e))
        # Averaging the two drives removes the interference part of the work.
        errors["work"] = abs(.5*(rows["same"][0]+rows["opposite"][0])-float(sum(predicted)))
        angular = rows["same"][1]-rows["opposite"][1]
        target = float(2*e[0]*e[1]*(h[0]-h[1])*(reference[1,0]-reference[1,1])*dt/(M*W))
        rows.update(contrast=angular,prediction=target)
        errors["angular"] = abs(angular-target)
    return dict(rows,errors=errors)
