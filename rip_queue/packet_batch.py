"""Vectorized readout of physical packet returns. Test against the dense port."""
import ctypes
from functools import lru_cache
import os
from pathlib import Path
import subprocess
import numpy as np
from . import packet_return as pr
from .data import sha

SOURCE = Path(__file__).with_name('packet_kernel.cpp')


@lru_cache(maxsize=1)
def kernel():
    path=Path('build/packet-test')/('kernel-'+sha(SOURCE)[:20]+'.so')
    path.parent.mkdir(exist_ok=True,parents=True)
    if not path.exists():
        temp = path.with_suffix(f'.{os.getpid()}.so')
        subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared','-fno-math-errno',
                       '-ffp-contract=off',str(SOURCE),'-o',str(temp)],check=True)
        os.replace(temp,path)
    fn=ctypes.CDLL(str(path.resolve())).return_columns
    fn.argtypes = [ctypes.c_int]*5+[ctypes.c_void_p]*10
    fn.restype = ctypes.c_int
    return fn


class Bank:
    def __init__(self,waves,shape_ids):
        self.waves=waves
        shapes=[pr.es.SHAPES[k] for k in shape_ids]
        self.ids = list(shape_ids)
        self.offsets = np.array([0,*np.cumsum([len(w['labels'])-1 for w in waves.values()])],np.int32)
        self.starts = dict(zip(waves,self.offsets[:-1],strict=True))
        self.nc = int(self.offsets[-1])
        self.b = np.ascontiguousarray(np.concatenate([w['start'][:,1:] for w in waves.values()],axis=-1),complex)
        self.raw=np.empty((len(shapes),2,self.nc),complex)
        self.phase=np.empty((len(shapes),2,self.nc),complex)
        self.loads=np.empty((len(pr.GROUPS),*self.raw.shape),float)
        self.angle=np.empty(self.nc)
        self.ion = np.zeros(self.nc,bool)
        lengths=np.array([v.radius for v in shapes])[:,None]*[1.,np.pi]
        for j,w in waves.items():
            first=self.starts[j]
            sl=slice(first,first+len(w['labels'])-1)
            p,angle,groups=pr.channels(w,j)
            self.angle[sl]=angle
            self.ion[sl] = w['orbitals'][w['labels'][1:,0],2]>0
            self.phase[:,:,sl] = np.exp(1j*lengths[:,:,None]*p)
            ports = np.stack([pr.es.port(v,j) for v in shapes],axis=-1)
            raw = (w['outgoing'][:,1:,:]@ports).transpose(2,0,1)
            self.raw[:,:,sl] = raw
            power=abs(raw)**2
            active=power.sum(axis=-1,keepdims=True)>1e-20
            for i,group in enumerate(groups):
                assignment=np.eye(group.max()+1)[group]
                self.loads[i,:,:,sl]=(power@assignment)[:,:,group]*active/8
        self.all=np.arange(self.nc,dtype=np.int32)

    def index(self,j,k):
        if k<=0:
            raise ValueError('Ground exit cannot enter the excited packet')
        return int(self.starts[j]+k-1)

    def change(self,shapes,laws,rates,keep=None):
        rates=np.ascontiguousarray(rates,dtype=float)
        shapes=np.asarray(shapes)
        laws=np.asarray(laws)
        if (rates.shape!=laws.shape or rates.shape!=shapes.shape or rates.ndim!=1 or
            not np.isfinite(rates).all() or np.any(rates<0) or
            np.any((shapes<0)|(shapes>=len(self.ids))) or
            np.any((laws<0)|(laws>=len(pr.LAWS)))):
            raise ValueError('Invalid event spec')
        codes=np.ascontiguousarray(np.column_stack((shapes,pr.LAWS[laws])),dtype=np.int32)
        if keep is None:
            keep=self.all
        if np.any(np.diff(keep)<=0) or min(keep)<0 or max(keep)>=self.nc:
            raise ValueError('Invalid channel ordering')
        index=np.full(self.nc,-1,np.int32)
        index[keep]=np.arange(len(keep))
        out=np.zeros((len(rates),2,len(keep)),complex)
        arrays=(self.offsets,index,codes,rates,self.b,self.raw,self.loads,self.phase,self.angle,out)
        if any(not a.flags.c_contiguous for a in arrays):
            raise ValueError('Channel storage must be contiguous')
        kernel()(len(rates),len(self.waves),self.nc,len(keep),len(self.ids),
                 *(a.ctypes.data for a in arrays))
        if not np.isfinite(out).all():
            raise ArithmeticError('Nonfinite response')
        return out
