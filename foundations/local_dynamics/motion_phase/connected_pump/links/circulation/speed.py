"""Separate finite site spacing from finite return speed and the image conversion."""
import itertools
import json
from pathlib import Path
import sys
import unittest
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from ... import pump
from .. import protocol
from . import returns,grid

SITES=(12,16,20,28,40,56)
PATHS=("fast2","fast5","fast12","fast30")
LIMITS={"a":.44,"b":.22,"c":.11}
SETTINGS=("slice","double")+tuple(str(k)+j for k in (3,4,6,"offset") for j in LIMITS)
WIDTH=48


def contributions(continuum,chain,action,image):
    return dict(spatial=chain-continuum,**{"return":action-chain},
                image=image-action,total=image-continuum)


def delay(path,n,period,limit,offset,nk):
    q=returns.block(*protocol.setting(path),grid.nodes(nk),n,limit,period,offset)
    y=returns.observe(q)
    return dict(signed=float(y["position"][0]),image=float(y["image"][0]),
                error=q["flux_error"],conservation=q["conservation"],steps=q["steps"],
                negative=float(q["negative"].mean()),signal=float(q["signal"].mean()))


def run(path,n,key):
    if path not in PATHS or n not in SITES or key not in SETTINGS:
        raise ValueError("unregistered trial")
    if key in ("slice","double"):
        tag,ms,count=protocol.setting(path)
        steps=2048 if key=="slice" else 4096
        row=pump.propagate(tag,n,WIDTH,steps,ms,count)
        out=dict(chain=row["position"][0],error=row["norm_error"],steps=steps)
    else:
        shifted=key.startswith("offset")
        out=delay(path,n,4 if shifted else int(key[0]),LIMITS[key[-1]],10. if shifted else 0.,WIDTH)
    return dict(path=path,sites=str(n),setting=key,nk=WIDTH,values=out)


def score():
    pkts,inputs=parents("drift-speed")
    data={}
    for params,files in pkts:
        q=files["speed.json"]
        key=(q["path"],int(q["sites"]),q["setting"])
        if any(q[k]!=v for k,v in params.items()) or key in data or q["nk"]!=WIDTH:
            raise ValueError("wrong grid")
        data[key]=q["values"]
    if set(data)!=set(itertools.product(PATHS,SITES,SETTINGS)):
        raise ValueError("incomplete resolution test")
    reference=json.loads(Path(__file__).with_name("velocity.json").read_text())
    out={}
    for path in PATHS:
        ref=reference["rows"][path]
        out[path]={}
        for n in SITES:
            v={k:data[path,n,k] for k in SETTINGS}
            chain=v["double"]["chain"]
            changes={k:contributions(ref["target"],chain,item["signed"],item["image"])
                     for k,item in v.items() if "signed" in item}
            uniform={level:v["offset"+level]["image"]-v["4"+level]["image"] for level in LIMITS}
            out[path][n]=dict(raw=v,terms=changes,uniform=uniform,
                       chain_time_difference=chain-v["slice"]["chain"],
                       reference_sensitivity=ref["max_fine_change"])
    return dict(rows=out,reference=reference,inputs=inputs)


def checks():
    from . import test_speed
    tests=unittest.defaultTestLoader.loadTestsFromModule(test_speed)
    if not unittest.TextTestRunner().run(tests).wasSuccessful():
        raise AssertionError("short-drive checks")


if __name__=="__main__":
    mode,*args=sys.argv[1:]
    if mode=="score":
        checks()
        evidence("summary",score())
    elif mode=="pilot":
        checks()
        ref=json.loads(Path(__file__).with_name("velocity.json").read_text())["rows"]["fast2"]
        v=delay("fast2",20,4,.44,0.,24)
        chain=[pump.propagate("fast",20,24,q,2.,1)["position"][0] for q in (512,1024)]
        evidence("split",dict(chain=chain,ref=ref,delay=v,
                 terms=contributions(ref["target"],chain[-1],v["signed"],v["image"])))
    else:
        path,n,key=args
        evidence("speed",run(path,int(n),key))
    verdict("diagnostic")
