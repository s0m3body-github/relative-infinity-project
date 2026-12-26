"""On the identical directions, compare who selects the shared index and when."""
from collections import defaultdict
import math
import numpy as np
from ...batch import main
from .kernel import correlation
from .sampling import pair_estimates

SIZE=262144
CHUNK=8192
NS=(2,3,4,5,6,8,10,11,14,15)
BINS=(0,4,16)
LAWS=("first","independent","send_a","send_b","product","minimum")


def select(x,b):
    return abs(x) if not b else np.minimum(b-1,np.floor(abs(x)*b))


def pick(v,j):
    return v[np.arange(len(v)),j]


def evaluate(a,b,bins):
    u,v=select(a,bins),select(b,bins)
    i,j=u.argmax(1),v.argmax(1)
    x,y=np.where(a<0,-1,1),np.where(b<0,-1,1)
    xy=x*y
    xa,xb,ya,yb=pick(x,i),pick(x,j),pick(y,i),pick(y,j)
    # The two global selectors require access to both sets of projections.
    return dict(first=xy[:,0],independent=xa*yb,send_a=xa*ya,send_b=xb*yb,
                product=pick(xy,(u*v).argmax(1)),minimum=pick(xy,np.minimum(u,v).argmax(1)),
                index_changed=i!=j,record_changed=(xa!=xb)|(ya!=yb),
                a_changed=xa!=xb,b_changed=ya!=yb,order_delta=xa*ya-xb*yb,
                a_sender=xa,b_receiver=ya,a_receiver=xb,b_sender=yb)


def draw(rng,d,m,n):
    # First two components of a uniform d-dimensional direction.
    phi=rng.uniform(-np.pi,np.pi,(n,m))
    r=1. if d==2 else np.sqrt(-np.expm1(-rng.exponential(2/(d-2),size=phi.shape)))
    return r*np.cos(phi),r*np.sin(phi)


def local_chsh(a,b):
    # Same pre-contact state at all four settings. Both choose locally.
    def local(q):
        return np.where(pick(q,abs(q).argmax(1))<0,-1,1)
    x,y=local(a),local(b)
    u,v=local(a+b),local(a-b)
    return x*(u+v)+y*(u-v)


def run(dimension,count,block):
    d,m,k=map(int,(dimension,count,block))
    seed=[20261220,211,d,m,k]
    rng=np.random.default_rng(seed)
    sums=defaultdict(lambda:defaultdict(int))
    chsh=0
    for _ in range(SIZE//CHUNK):
        x,y=draw(rng,d,m,CHUNK)
        local=local_chsh(x,y)
        if not np.all(abs(local)==2):
            raise ArithmeticError("Local table violated the CHSH bound")
        chsh+=int(local.sum())
        for n in NS:
            t=math.pi/(2*n)
            z=x*math.cos(t)+y*math.sin(t)
            for bins in BINS:
                table=evaluate(x,z,bins)
                for key,obs in table.items():
                    sums[f"{bins}/{n}"][key]+=int(obs.sum())
    return dict(seed=seed,trials=SIZE,events=sums,local_chsh=chsh)


def reduce(data):
    groups=defaultdict(list)
    for (d,m,k),record in sorted(data.items()):
        if record["seed"]!=[20261220,211,int(d),int(m),int(k)] or record["trials"]!=SIZE:
            raise ValueError("Block mismatch")
        groups[d,m].append(record)
    result={}
    for (d,m),blocks in groups.items():
        def stats(vals):
            v=np.asarray(vals)/SIZE
            return [float(v.mean()),float(v.std(ddof=1)/math.sqrt(len(v))) if len(v)>1 else None]
        out={}
        for bins in BINS:
            for n in NS:
                key=f"{bins}/{n}"
                series=[r["events"][key] for r in blocks]
                a={label:stats([s[label] for s in series]) for label in series[0]}
                a,block_se=pair_estimates(a,SIZE*len(blocks))
                a["block_se"]=block_se
                a["target"]=correlation(math.pi/(2*n),int(d),int(m),bins,96)
                a["chain"]={law:[n*(1-a[law][0]),n*a[law][1]] for law in LAWS}
                out[key]=a
        chsh,block_se=pair_estimates({"local_chsh": stats([r["local_chsh"] for r in blocks])},
                                     SIZE*len(blocks))
        result[f"{d}/{m}"]=dict(rows=out,trials=SIZE*len(blocks),
                                local_chsh=chsh["local_chsh"],block_se=block_se)
    return dict(results=result)


if __name__=="__main__":
    main(run,reduce)
