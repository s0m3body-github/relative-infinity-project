"""Bounds on the number of fixed-length preparation labels for specified detector readings."""
import math
import numpy as np


def bits(n):
    return int(n-1).bit_length()


def cover(values,epsilon,delta=0.):
    """Absolute per-coordinate error. A label decodes to an arbitrary vector of readings."""
    y = np.asarray(values,float)
    if y.ndim!=2 or len(y)==0 or not np.isfinite(y).all() or min(delta,epsilon)<0:
        raise ValueError("invalid readings or tolerances")
    n,d = y.shape
    if d==1:
        order = np.argsort(y[:,0],kind="stable").tolist()
        def sweep(width):
            groups = []
            for j in order:
                if not groups or y[j,0]-y[groups[-1][0],0]>width:
                    groups.append([])
                groups[-1].append(j)
            return groups
        packing = [g[0] for g in sweep(2*(epsilon+delta))]
        classes = sweep(2*(epsilon-delta)) if epsilon>=delta else None
    else:
        dist = np.max(abs(y[:,None,:]-y[None,:,:]),axis=2)
        incompatible = dist>2*(epsilon+delta)
        tight = dist>2*(epsilon-delta)
        orders = [np.argsort(-incompatible.sum(axis=1),kind="stable").tolist()]
        orders.extend(np.argsort(y[:,i],kind="stable").tolist() for i in
                      np.argsort(-np.ptp(y,axis=0))[:3])
        packing,classes = [],None
        for order in orders:
            group,blocks = [],[]
            for j in order:
                if all(incompatible[j,i] for i in group):
                    group.append(j)
                if delta<=epsilon:
                    for part in blocks:
                        if not any(tight[j,i] for i in part):
                            part.append(j)
                            break
                    else:
                        blocks.append([j])
            if len(group)>len(packing):
                packing = group
            if blocks and (classes is None or len(blocks)<len(classes)):
                classes = blocks
        if any(dist[j,i]<=2*(epsilon+delta) for k,j in enumerate(packing) for i in packing[:k]):
            raise ArithmeticError("invalid incompatibility witness")
    lo = len(packing)
    hi = len(classes) if classes else None
    if classes:
        if sorted(j for g in classes for j in g)!=list(range(n)) or lo>hi:
            raise ArithmeticError("invalid partition")
        for g in classes:
            if np.ptp(y[g],axis=0).max()>2*(epsilon-delta):
                raise ArithmeticError("insufficient label")
    return dict(classes=[lo,hi],bits=[bits(lo),bits(hi) if hi else None],
                packing=packing,partition=classes)


def harmonic(values,epsilon):
    """A linear field with one incident group multiplied by a common phase."""
    y = np.asarray(values,float)
    if y.ndim!=1 or len(y)%4 or epsilon<=0:
        raise ValueError("need quadrature samples and positive tolerance")
    n = len(y)
    t = np.arange(n)*2*np.pi/n
    c = .5*(y[0]+y[n//2])
    a,b = y[0]-c,y[n//4]-c
    err = float(max(abs(y-c-a*np.cos(t)-b*np.sin(t))))
    radius = math.hypot(a,b)
    count = max(1,math.ceil(radius/epsilon))
    return dict(coefficients=[float(c),float(a),float(b)],residual=err,radius=radius,
                classes=count,bits=bits(count))
