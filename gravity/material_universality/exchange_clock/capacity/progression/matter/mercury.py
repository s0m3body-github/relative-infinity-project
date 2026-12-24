"""What does the same moving-clock rule predict for 220 reserved DSN ranges?"""
import csv
from datetime import datetime
import itertools
from pathlib import Path
import sys
import unittest

import numpy as np
from astropy.utils import iers
from gravity.orbits.mercury import ranges, tracking as tr
from rip_queue.science import dataset, evidence, verdict
from . import action

J2={"low":2.12e-7,"central":2.18e-7,"high":2.24e-7}
GRID={"nominal":(.25,.75),"fine":(.125,.375)}
# Isolated-solar differences on identical conventional many-body backgrounds.
# For the scan only, scale the first post-Newtonian addition minus product force.
SCALE={"lead":1., "half":.5, "reverse":-1., "tenth":.1, "minus-tenth":-.1,
       "percent":.01, "minus-percent":-.01, "milli":.001, "minus-milli":-.001,
       "two-milli":.002, "minus-two-milli":-.002, "half-milli":.0005,
       "minus-half-milli":-.0005, "small":.0001, "minus-small":-.0001}
LAWS=(*action.LAWS,"linear",*SCALE)
HERE=Path(tr.__file__).parent/"results"


def correction(name,x,v,mu,c,*,equation=action.flow,scale=None):
    if scale is not None:
        if equation is not action.flow or scale!=SCALE[name]:
            raise ValueError("ambiguous action and perturbation")
        return scale*action.first_order(x,v,mu,c)
    return action.exact_difference(name,x,v,mu,c,equation=equation)


class Solar(tr.Forcing):
    def rhs(self,t,state,beta,j2):
        out=super().rhs(t,state,beta,j2)
        if self.law in ("gr","linear"):
            return out
        x=self.reference(t)+state[:3]-self.trajectory(t)[0]
        v=(self.reference(t,1)+state[3:6]-self.trajectory(t,1)[0])/tr.DAY
        delta=correction(self.law,x,v,self.mu[0],tr.C,equation=self.equation,scale=self.scan)
        out[3:6]+=delta*tr.DAY**2
        return out


def station_checks(rows,errors):
    # The exact same dated triplets as the archived affine station controls.
    indexed={(r["utc"],r["transmit"],r["receive"]):v for r,v in zip(rows,errors,strict=True)}
    with (HERE/"station-controls.csv").open() as f:
        stations=list(csv.DictReader(f))
    out=[]
    for row in stations:
        dates=[row[k] for k in ("first","middle","last")]
        a,b,c=map(datetime.fromisoformat,dates)
        w=(b-a)/(c-a)
        e,m,l=[indexed[t,row["tx"],row["rx"]] for t in dates]
        contrast=float(m-(1-w)*e-w*l)
        out.append(dict(tx=row["tx"],rx=row["rx"],dates=dates,
                        signed_m=contrast,floor_m=abs(contrast)/2))
    if len(out)!=13:
        raise ValueError("station controls")
    return out


def simulate(law,shape,resolution,*,laws=LAWS,equation=action.flow):
    iers.conf.auto_download=False
    kernel=dataset("lunar-kernels")/"build/mercury/de421.bsp"
    data=ranges.load()
    with (HERE/"ranges.csv").open() as f:
        rows=list(csv.DictReader(f))
    keys=[(r["utc"],int(r["transmit"]),int(r["receive"])) for r in rows]
    if keys!=list(zip(data.labels,data.transmit,data.receive,strict=True)):
        raise ValueError("tracking order")
    np.testing.assert_allclose(data.observed,[float(r["observed_roundtrip_s"]) for r in rows],
                               rtol=0.,atol=2.e-12)
    train=np.array([dt<tr.SPLIT for dt in data.labels])
    if (sum(train),sum(~train))!=(593,220) or law not in laws:
        raise ValueError("split or law")
    with tr.SPK.open(kernel) as ep:
        duration,dates,los=ranges.predict(ep,data,ranges.masses("de421"))
        base=tr.epv(ep,1,2451545.,dates).T
    residual=(duration-data.observed)*tr.C*500
    start=np.floor(min(dates))
    spacing,step=(.5,1.5) if resolution=="coarse" else GRID[resolution]
    forcing=Solar(kernel,start,np.ceil(max(dates))+1,spacing,None)
    forcing.law=law
    forcing.equation=equation
    forcing.scan=SCALE.get(law) if equation is action.flow else None
    errors,fit,pred=tr.fit(forcing,start,dates,base,residual,los,train,
                            1.5 if law=="linear" else 1.,J2[shape],step,kernel,data)
    forecast=errors[~train]
    if not np.isfinite(errors).all():
        raise ArithmeticError("nonfinite range")
    reserved=[r for r,use in zip(rows,train) if not use]
    baseline=tr.stats(np.array([float(r["de430_minus_observed_m"]) for r in reserved]))
    test=tr.stats(forecast)
    return dict(law=law,shape=shape,resolution=resolution,J2=J2[shape],step=step,spacing=spacing,
                equation=equation.__module__,perturbation_scale=forcing.scan,
                fit=fit,early=tr.stats(errors[train]),late=test,raw421=tr.stats(residual[~train]),
                raw430=baseline,below_raw430=bool(test["rms_m"]<baseline["rms_m"]),
                stations=station_checks(reserved,forecast),dates=[r["utc"] for r in reserved],
                signed_m=forecast.tolist(),predicted_seconds=pred[~train].tolist())


def assess(packets):
    rows={}
    dates=None
    for p,files in packets:
        keys=tuple(p[k] for k in ("law","shape","resolution"))
        row=files["ranges.json"]
        if keys in rows or any(row[k]!=v for k,v in p.items()):
            raise ValueError("duplicate or mismatched trial")
        if dates is None:
            dates=row["dates"]
        if dates!=row["dates"] or len(dates)!=220 or len(row["stations"])!=13:
            raise ValueError("different forecast sample")
        rows[keys]=row
    if set(rows)!=set(itertools.product(LAWS,J2,GRID)):
        raise ValueError("incomplete solar comparison")
    out={}
    for law,shape in itertools.product(LAWS,J2):
        a,b=[rows[law,shape,res] for res in GRID]
        ref=rows["gr",shape,"fine"]
        da=np.array(a["signed_m"])-b["signed_m"]
        diff=np.array(b["signed_m"])-ref["signed_m"]
        out.setdefault(shape,{})[law]=dict(
            nominal=a["late"],fine=b["late"],early=b["early"],below_raw430=b["below_raw430"],
            max_change_m=float(max(abs(da))),difference_from_product=tr.stats(diff),
            station_floors_m=[v["floor_m"] for v in b["stations"]],
            both_below=bool(a["below_raw430"] and b["below_raw430"]))
    return dict(summary=out,baseline430=ref["raw430"],baseline421=ref["raw421"],
                dates=dates,central={k:rows[k,"central","fine"] for k in (*action.LAWS,"linear","lead")})


def checks():
    from . import test_action
    from gravity.orbits.mercury import test_tracking
    suite=unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(m)
                             for m in (test_action,test_tracking))
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise AssertionError("action or DSN controls")


if __name__=="__main__":
    if sys.argv[1]=="score":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("progress-mercury")
        evidence("mercury",dict(**assess(packets),inputs=hashes))
    else:
        checks()
        evidence("ranges",simulate(*sys.argv[1:]))
    verdict("diagnostic")
