"""Self-tuned modules on an arbitrary weighted wiring diagram, with the links between modules computed in pattern space.

The dynamics are those of graph.py and back.py: every module mixes stored patterns with random links, each unit is fatigued
by its own output, and each unit tunes its input gain from its own flip rate. A link from module b to module a with strength s
adds s*SHARE*scale*xi[a].T@xi[b][order] to the couplings, with a different order of the stored patterns for every link.
"""
from math import sqrt
import numpy as np

K,TAU,FATIGUE,LEVEL,SHARE,TARGET,NEAR = 8,16,1.,1.,.5,.16,.5
TUNE,RATE = 3000,.02


class Net:
    def __init__(self,count,edges,rng,units=256,stored=8):
        """edges: (target, source, strength) triples."""
        self.count,self.units,self.stored = count,units,stored
        self.xi = rng.choice((-1.,1.),size=(count,stored,units)).astype(np.float32)
        self.scale = sqrt(units/stored)/units
        inside = np.zeros((count,units,units),np.float32)
        for a in range(count):
            H = self.xi[a].T@self.xi[a]*self.scale
            np.fill_diagonal(H,0)
            R = np.zeros((units,units),np.float32)
            cols = np.argsort(rng.random((units,units)),axis=1)[:,:K]
            np.put_along_axis(R,cols,(rng.normal(size=(units,K))/sqrt(K)).astype(np.float32),axis=1)
            inside[a] = SHARE*H+(1-SHARE)*R
        self.inside_t = np.ascontiguousarray(inside.transpose(0,2,1))
        self.xi_t = np.ascontiguousarray(self.xi.transpose(0,2,1))
        edges = sorted(edges)
        self.target = np.array([e[0] for e in edges],int)
        self.source = np.array([e[1] for e in edges],int)
        self.strength = np.array([e[2] for e in edges],np.float32)
        self.order = np.array([rng.permutation(stored) for e in edges],int).reshape(len(edges),stored)
        self.present,self.starts = np.unique(self.target,return_index=True)
        self.gain = np.ones((count,units),np.float32)

    def field(self,x):
        """x: (trials, modules, units). Returns the input to every unit before gain, fatigue and noise."""
        xt = x.transpose(1,0,2)
        h = np.matmul(xt,self.inside_t)
        if len(self.target):
            o = np.matmul(xt,self.xi_t)                                       # (modules, trials, stored)
            g = o[self.source[:,None],:,self.order]                           # (links, stored, trials)
            g = g*self.strength[:,None,None]
            c = np.zeros((self.count,self.stored,x.shape[0]),np.float32)
            c[self.present] = np.add.reduceat(g,self.starts,axis=0)
            h += SHARE*self.scale*np.matmul(c.transpose(0,2,1),self.xi)
        return h.transpose(1,0,2)

    def step(self,x,a,z,factor=1.,ext=0.):
        h = factor*(self.gain*self.field(x)-FATIGUE*a)+ext+LEVEL*z+1e-9
        y = np.where(h>=0,1.,-1.).astype(np.float32)
        return y,a+(y-a)/TAU

    def size(self,trials):
        return (trials,self.count,self.units)

    def draw(self,noise,trials):
        return noise.standard_normal(self.size(trials),dtype=np.float32)

    def start(self,noise,trials):
        return noise.choice((-1.,1.),size=self.size(trials)).astype(np.float32),np.zeros(self.size(trials),np.float32)

    def tune(self,noise,tuners=16,steps=TUNE):
        """Awake tuning: each unit moves its own input gain from its own flip rate. The gains are then frozen."""
        x,a = self.start(noise,tuners)
        for t in range(steps):
            y,a = self.step(x,a,self.draw(noise,tuners))
            self.gain = np.clip(self.gain*np.exp(RATE*np.sign((y!=x).mean(axis=0)-TARGET)),.01,100.).astype(np.float32)
            x = y

    def overlaps(self,x):
        return np.matmul(x.transpose(1,0,2),self.xi_t).transpose(1,0,2)/self.units   # (trials, modules, stored)

    def held(self,x):
        o = np.abs(self.overlaps(x))
        return o.argmax(axis=2),o.max(axis=2)>NEAR

    def differ(self,xa,xb):
        """Per trial and module: both copies near a stored pattern and the patterns differ."""
        (ia,na),(ib,nb) = self.held(xa),self.held(xb)
        return na&nb&(ia!=ib)


def reachable(drives,start):
    """Nodes reachable from the start set along at least one link. drives[b] lists the nodes b drives."""
    seen,todo = set(),list(start)
    while todo:
        for m in drives[todo.pop()]:
            if m not in seen:
                seen.add(m)
                todo.append(m)
    return seen


def on_closed_path(count,pairs):
    """Nodes that lie on a directed closed path. pairs: (target, source). Iterative strongly connected components."""
    drives = [[] for _ in range(count)]
    for a,b in pairs:
        drives[b].append(a)
    index,low,on,stack,out,n = [-1]*count,[0]*count,[False]*count,[],np.zeros(count,bool),0
    for root in range(count):
        if index[root]>=0:
            continue
        work = [(root,0)]
        while work:
            v,i = work.pop()
            if i==0:
                index[v] = low[v] = n
                n += 1
                stack.append(v)
                on[v] = True
            for j in range(i,len(drives[v])):
                w = drives[v][j]
                if index[w]<0:
                    work.append((v,j+1))
                    work.append((w,0))
                    break
                if on[w]:
                    low[v] = min(low[v],index[w])
            else:
                if low[v]==index[v]:
                    group = []
                    while True:
                        w = stack.pop()
                        on[w] = False
                        group.append(w)
                        if w==v:
                            break
                    if len(group)>1 or v in drives[v]:
                        out[group] = True
                if work:
                    low[work[-1][0]] = min(low[work[-1][0]],low[v])
    return drives,out


def predicted(drives,closed,entry):
    """From the diagram alone: nodes the entry reaches, and among them those on a closed path or downstream of one."""
    reach = reachable(drives,[entry])
    loop = {m for m in reach|{entry} if closed[m]}
    return reach,loop|reachable(drives,loop)


def phrases(bits):
    """Number of phrases in the Lempel-Ziv 1976 parsing of a byte string."""
    i,c,n = 0,0,len(bits)
    while i<n:
        l = 1
        while i+l<=n and bits[i:i+l] in bits[:i+l-1]:
            l += 1
        c += 1
        i += l
    return c
