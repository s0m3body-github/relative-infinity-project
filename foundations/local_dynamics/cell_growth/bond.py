"""What can be seen locally if a distant end selects which direction to use?"""
from itertools import product
from math import cos,pi,sqrt
import sys
import numpy as np
from rip_queue.science import evidence,verdict
from rip_queue.parallel_reductions import parents
from rip_queue.data import sha
from ..entanglement.connectivity.transfer import ion_series,trials,REFERENCE
from ..entanglement.connectivity.source import graph,DATA

ANGLES={"parallel":0.,"eighth":pi/8,"diagonal":pi/4,"third":pi/3,
        "perpendicular":pi/2,"back":3*pi/4,"opposite":pi}
FRACTIONS={"past":0.,"half":.5,"near":.9875,"full":1.}
BLOCKS=tuple(map(str,range(8)))


def expected(angle,q):
    # For spherical directions the selected density is 2 |a.n| times uniform.
    return dict(product=q*cos(angle)+(1-q)*(1-2*angle/pi),
                effort=q*(1+cos(angle)**2)/4+(1-q)/3)


def detectors():
    groups=graph()
    ions={k:dict(models={},held=[n for n in sorted(r) if n!=2]) for k,r in groups.items()}
    delft=dict(observed=237)
    for model,q in (("history",0.),("half",.5),("near",.9875),("shared",1.),("standard",1.)):
        def correlation(angle):
            return cos(angle) if model=="standard" else expected(angle,q)["product"]
        fit=trials(0,None,response=lambda *_:[correlation(pi/4)]*4)
        delft[model]=dict(predicted=fit["expected"],required_gain=fit["required"],
                           signed=fit["expected"]-237,calibration=fit)
        for k,r in groups.items():
            use=ion_series(r,k!="minus",0,None,lever={j:j*correlation(pi/(2*j)) for j in r})
            ions[k]["models"][model]=dict(gain=use["v"],transfer=use)
    return dict(delft=delft,ions=ions,files={REFERENCE.name:sha(REFERENCE),
                "tan-paths.txt":sha(DATA/"tan-paths.txt")})


def block(angle,mode,seed,size=262144):
    theta,q=ANGLES[angle],FRACTIONS[mode]
    # Hold the receiver and its proposed independent operation fixed.
    # Rotate only the sender, keeping the random record paired across cases.
    rng=np.random.default_rng([20261221,98,int(seed)])
    z=rng.uniform(-1,1,(size,2))
    x=np.sqrt(1-z*z)*np.cos(rng.uniform(0,2*pi,(size,2)))
    sender=z*cos(theta)+x*np.sin(theta)
    chosen=(np.abs(sender[:,1])>np.abs(sender[:,0])) & (rng.random(size)<q)
    index=np.arange(size),chosen.astype(int)
    a=sender[index]
    b=z[index]
    cost=b*b
    balanced=(z*z).mean(axis=1)
    probe=rng.random(size)
    # A probe requires the spare fraction of one slot. Compare with
    # reserving equal work for both directions regardless of the choice.
    return dict(angle=angle,mode=mode,seed=seed,n=size,
                selected=float(chosen.mean()),outcome=float(np.sign(b).mean()),
                sender=float(np.sign(a).mean()),product=float(np.sign(a*b).mean()),
                effort=float(cost.mean()),balanced=float(balanced.mean()),
                load_probe=float((probe>=cost).mean()),
                both_probe=float((probe>=balanced).mean()),
                record_and_probe=float(((b>0)&(probe>=cost)).mean()),
                both_record_and_probe=float(((b>0)&(probe>=balanced)).mean()))


def reduce():
    packets,hashes=parents("cells-bond")
    data={}
    for params,files in packets:
        r=files["bond.json"]
        if any(r[k]!=v for k,v in params.items()) or r["n"]!=262144:
            raise ValueError("unmatched instruments")
        data[r["angle"],r["mode"],r["seed"]]=r
    if set(data)!=set(product(ANGLES,FRACTIONS,BLOCKS)):
        raise ValueError("incomplete paired grid")
    def series(a,m,k):
        return np.array([data[a,m,b][k] for b in BLOCKS])
    def describe(arr):
        return dict(mean=float(arr.mean()),se=float(arr.std(ddof=1)/sqrt(len(BLOCKS))))
    fields=("selected","outcome","sender","product","effort","balanced","load_probe","both_probe",
            "record_and_probe","both_record_and_probe")
    predictions={}
    contrasts={}
    flags=[]
    for a,m in product(ANGLES,FRACTIONS):
        name=a+"/"+m
        r={k:describe(series(a,m,k)) for k in fields}
        ref=expected(ANGLES[a],FRACTIONS[m])
        ref.update(outcome=0.,sender=0.,balanced=1/3,selected=FRACTIONS[m]/2,
                   load_probe=1-ref["effort"],both_probe=2/3,
                   record_and_probe=(1-ref["effort"])/2,both_record_and_probe=1/3)
        for k in fields:
            if abs(r[k]["mean"]-ref[k])>max(6*r[k]["se"],6/sqrt(262144*len(BLOCKS))):
                flags.append([name,k])
        predictions[name]=dict(observed_in_simulation=r,exact=ref)
    for m in FRACTIONS:
        for a,b in (("parallel","perpendicular"),("diagonal","back"),("parallel","opposite")):
            key=m+"/"+a+"-"+b
            contrasts[key]={k:describe(series(a,m,k)-series(b,m,k)) for k in fields}
    evidence("tests",dict(inputs=hashes,measurements=detectors(),paired=contrasts,
            predictions=predictions,flags=flags,note="A local probe is hypothetical. The archives measure pairs."))
    verdict("diagnostic")


if __name__=="__main__":
    if sys.argv[1]=="review":
        reduce()
    else:
        evidence("bond",block(*sys.argv[1:]))
        verdict("diagnostic")
