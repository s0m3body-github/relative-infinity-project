"""Bounds conditional on fixed links, gates, misclassification and selection."""
from itertools import product
import numpy as np
from .. import frames,receiver


def links():
    yield "optical", frames.source()
    pair = lambda name, h: frames.pair(receiver.link(name,h))
    yield "aligned", (pair("AB",None),pair("BC",None))
    for a,b in product((0,1), repeat=2):
        yield f"herald{a}{b}", (pair("AB",a),pair("BC",b))


def endpoints(channel):
    packets = []
    for s in (-1.,1.):
        v,w = frames.transfer(*channel,True,True,survival=s)
        if np.any(w<=0):
            raise ArithmeticError("zero acceptance")
        packets.append(np.stack([v*w,w]))
    return np.array(packets)


def response(coeff,s):
    t = (np.asarray(s)[...,None,None]+1)/2
    raw = coeff[0]+t*(coeff[1]-coeff[0])
    return raw[...,0,:]/raw[...,1,:]


def intervals(coeff,lower):
    # Positive affine denominator implies monotonicity for each conditional sign.
    # Average the separate extrema for a conservative enclosure of pooled readings.
    v = response(coeff,[lower,1.])
    a,b = v.min(axis=0),v.max(axis=0)
    pooled = receiver.gates()["15 ns"]
    obs = [(y,u) for _,y,u in receiver.states().values()]
    obs += [pooled[k] for k in ("X","Y","Z","avg")]
    def expand(x):
        return [*x,*x.reshape(3,2).mean(axis=1),x.mean()]
    result = {}
    labels = [*frames.LABELS,"pooled_X","pooled_Y","pooled_Z","average"]
    for k,(y,u),lo,hi in zip(labels,obs,expand(a),expand(b),strict=True):
        result[k] = dict(minimum=lo,maximum=hi,observed=y,width=u,
                         possible=bool(hi>=y-2*u and lo<=y+2*u),
                         centre_possible=bool(lo<=y<=hi))
    return result


def review():
    out = {}
    for name,pair in links():
        coeff = endpoints(pair)
        # Compare full circuit and rational evaluation independently of calibration.
        drift = max(float(np.max(abs(response(coeff,s)-frames.transfer(
            *pair,True,True,survival=float(s))[0]))) for s in np.linspace(-1,1,33))
        if drift>1e-11:
            raise ArithmeticError("non-affine detector")
        base = frames.transfer(*pair,True,True)[0]
        out[name] = dict(drift=drift,positive=intervals(coeff,0.),signed=intervals(coeff,-1.),
                         original=frames.scores(base),
                         baseline_exposure=float(np.exp(-(np.arange(1,1000)/5300)**1.1).mean()))
    return out


if __name__=="__main__":
    from rip_queue.science import evidence,verdict
    from ..records import inputs
    evidence("bounds",dict(archive=inputs(),rows=review()))
    verdict("diagnostic")
