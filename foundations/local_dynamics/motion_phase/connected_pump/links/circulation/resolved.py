"""Measure population loss from the launch state alongside the signed bond flux."""
import math
import sys
import unittest
import numpy as np
from rip_queue.science import evidence, verdict
from ... import pump
from .. import exchange,protocol
from . import grid

SETTINGS={"mass":(20,.45,"mass"),"rapid":(20,.18,"mass"),"dense":(32,.45,"mass"),
          "linear":(20,.45,"linear"),"rational":(20,.45,"rational")}
PARTS=48
WIDTH=32


def integrate(tag,ms,count,setting,ks):
    n,target,rule=SETTINGS[setting]
    J=(n/np.pi)**2
    steps=4*math.ceil(ms*pump.RATE*J/(4*target))
    dt=ms*pump.RATE/steps
    theta=exchange.angle(rule,dt*J)
    initial,overlap=exchange.prepare(tag,n,ks,theta,dt,1.,False,False)
    layers=exchange.contacts(n,ks,theta,1.,False)
    z=initial.copy()
    flux=np.zeros(len(ks))
    where=np.arange(n)/n
    origin=where@(abs(z)**2)
    positions=[]
    crossings=[]
    excited=[]
    error=0.
    for _ in range(count):
        for start in range(0,steps,2048):
            t=(np.arange(start,min(steps,start+2048))+.5)/steps
            for phi in exchange.local_phase(tag,t,n,dt):
                z*=phi[:,None]
                for stay,take,src,odd in layers:
                    before=z
                    z=stay*z+take*z[src]
                    if odd:
                        flux+=abs(z[0])**2-abs(before[0])**2
                z*=phi[:,None]
        density=abs(z)**2
        positions.append(flux+where@density-origin)
        crossings.append(flux.copy())
        excited.append(1-abs((initial.conj()*z).sum(0))**2)
        error=max(error,float(max(abs(density.sum(0)-1))))
    if error>2.e-8:
        raise ArithmeticError("lost occupancy")
    return dict(position=np.array(positions).T,crossing=np.array(crossings).T,
                excited=np.array(excited).T,norm_error=error,worst_mismatch=1-overlap)


def checks():
    from . import test_resolved
    suite=unittest.defaultTestLoader.loadTestsFromModule(test_resolved)
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise AssertionError("momentum sharding")


if __name__=="__main__":
    mode,*args=sys.argv[1:]
    if mode=="score":
        checks()
        evidence("summary",grid.collect("drift-resolved",grid.TARGETS,SETTINGS,PARTS,WIDTH))
    elif mode=="pilot":
        checks()
        evidence("pilot",dict(ok=True))
    else:
        path,setting,part=args
        if mode!="resolved" or path not in grid.TARGETS:
            raise ValueError("protocol")
        evidence("sector",grid.packet(path,setting,int(part),PARTS,WIDTH,
                 lambda ks:integrate(*protocol.setting(path),setting,ks)))
    verdict("diagnostic")
