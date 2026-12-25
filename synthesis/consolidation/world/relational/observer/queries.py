"""One fixed future question, or every possible future question."""
from functools import lru_cache
from math import log,pi,sqrt,sin
from . import catalogue as c, common_power, ppm
from ..reflector.batch import run, tests
from ..reflector import noise

HERE = c.HERE
FILES = c.FILES+ppm.FILES+[HERE/f for f in ("ppm.py","collection-protocol.md",
    "collection-push.json","test_queries.py","observer-velocity.json","observer-ppm.json")]
EXPECTED = {18:[],35:[],36:[19],54:[72],72:[99],91:[125],108:[127,293],
            3072:[3,8,108,113,202,211,312,318]}
BLOCKS = {128:1,216:2,256:3,512:8,1024:32}
PARTS = ["tests","gray","control","jitter",*noise.PREPS]+[
    f"{q}-{i}" for q,k in BLOCKS.items() for i in range(k)]


@lru_cache(None)
def ordered(q):
    return tuple(sorted(c.slopes(q)))


def predict(first,edges,rank):
    return first ^ (sum(rank>=j for j in edges)%2)


def changes(q,n):
    slopes = ordered(q)
    word = [int(c.bit(z.numerator,z.denominator,n)) for z in slopes]
    edges = [j for j in range(1,len(word)) if word[j-1]!=word[j]]
    if any(predict(word[0],edges,i)!=a for i,a in enumerate(word)):
        raise ArithmeticError("parity")
    return word[0],edges


def lane(j):
    return (j & -j).bit_length()-1


def gray(k):
    counts = [0]*(k-1).bit_length()
    history = [0]
    for j in range(1,k):
        i = lane(j)
        counts[i] += 1
        history.append(history[-1]^(1<<i))
    ok = history==[r^(r>>1) for r in range(k)] and len(set(history))==k
    return dict(counts=counts,codes=history,flags=[] if ok else ["Gray"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_queries","simulator.test_predictive_states",
                     "simulator.test_hoi",noise.__package__+".test_noise")
    if part=="gray":
        return gray(353)
    if part=="control" or part in noise.PREPS:
        return common_power.evaluate(part)
    if part=="jitter":
        return ppm.fixed_jitter()
    q,i = map(int,part.split("-"))
    data = [[n,*changes(q,n)] for n in range(i,3*q+1,BLOCKS[q])]
    return dict(data=data,flags=[n for n,_,d in data if q==1024 and n in EXPECTED and d!=EXPECTED[n]])


def review(rows):
    flags,summary = [],{}
    for q,k in BLOCKS.items():
        data = sorted(t for i in range(k) for t in rows[f"{q}-{i}"]["data"])
        count = [len(d) for n,f,d in data]
        union = sorted({j for n,f,d in data for j in d})
        if [t[0] for t in data]!=list(range(3*q+1)) or union!=list(range(1,len(ordered(q)))):
            flags.append(q)
        summary[q] = dict(gains=len(ordered(q)),first_maximum=count.index(max(count)),peak=max(count),
                          total=sum(count),mean=sum(count)/len(count),union=len(union),
                          zero=count.count(0),last=data[-1])
    return dict(table=summary,queries=[data[n] for n in EXPECTED],
                rate=pi*sqrt(2/3)*sin(.99*pi/6)/log(2),flags=flags)


if __name__=="__main__":
    run("observer-queries",PARTS,FILES,evaluate,review)
