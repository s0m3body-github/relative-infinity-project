"""Local delayed interrogation under a fixed or a changing readout fault."""
from fractions import Fraction as F
from itertools import product
from . import decision as d, meter as m, receiver as r


def prepare(word):
    # External preparation only. Each site holds a common eigenstate sector
    # of its commuting meters, sampled jointly as in the local instrument.
    return [list(m.joint(1-2*(z>>1),1-2*(z&1)))[(13+11*j+z)%64]
            for j,z in enumerate(word)]


def request(enable,sites,start,hop,flip=0):
    # An outward trigger starts the long local instrument at each site.
    # After 40 ticks a second pulse takes the local signs on the outward
    # leg. Both are launched by the central receiver, at a fixed offset.
    carrier = 1
    trace = []
    for i in range(1,5):
        if enable:
            hit = start+i*hop
            carrier ^= int(sites[i-1]<0)
            trace.append((hit,hit+40,i,carrier))
    # Carry the presence bit too. A late prior slot is on a different rail.
    present = enable & int(40+8*hop<r.PERIOD)
    return present & (carrier^flip),trace


def calibrate(errors):
    ready = 1
    for j,e in enumerate(errors):
        ok,_ = request(1,(1,1,1,1),r.PERIOD*(j-len(errors)),1,e)
        ready = ready & ok  # controlled toggle into new blank, save controls
    return ready


def follow(ports,ready,hop=1,long_hop=None):
    if long_hop is None:
        long_hop = hop
    short = []
    for signs,_ in ports:
        delay,_,bit = r.shuttle(signs,hop)[-1]
        short.append(bit & int(delay<=r.WINDOW))
    all_good = int(all(short))
    live = 0
    for j in range(4):
        live ^= ready & int(all(x^(j==i) for i,x in enumerate(short)))
    trace = []
    for j,((_,local),x) in enumerate(zip(ports,short)):
        ack,route = request(live & x,local,r.STRIKE+j*r.PERIOD,long_hop)
        trace.append(route)
        live = (live & (1-x)) ^ ack
    flag = all_good ^ live
    return int(r.strike(flag,1.,.04)["target"]>.5),sum(bool(row) for row in trace),trace


A,C = (F(99,100)**i for i in (8,90))


def gain(t):
    return ((1+A+2*C*(1-2*t))**3*(1-A)-1)/64


def weighted(t):
    # Exact output masses after a long sign flip. No sampled sign is
    # made available until the request reaches its station.
    for word in product(range(4),repeat=4):
        ratio = F(1)
        for z in word:
            ratio *= (1-A) if z>=2 else 1+A+(-1)**z*2*C*(1-2*t)
        yield word,ratio/256,F(1,256)


def policy(k):
    # For the next four flights, the posterior depends only on whether
    # any reference failed. Enumerate the exposed signs before using that.
    links = {}
    for errors in product((0,1),repeat=k):
        flag = calibrate(errors)
        assert flag==int(not any(errors))
        links[flag] = links.get(flag,0)+1
    assert links[1]==1
    b = F(links[1],2**k)
    good,bad = (weighted(t) for t in (F(0),F(1,2)))
    score = {name:F(0) for name in ("always","never","trained","informed","redraw","swapped",
                                    "optimal","redraw_optimal","long_reads")}
    for (word,g,u),(other,f,_u) in zip(good,bad):
        assert word==other and u==_u
        on,n,_ = follow(prepare(word),1)
        off,zero,_ = follow(prepare(word),0)
        assert zero==0
        go,fo = (g if on else u),(f if on else u)
        gn,fn = (g if off else u),(f if off else u)
        score["always"] += (go+fo)/4
        score["never"] += (gn+fn)/4
        score["trained"] += (go+b*fo+(1-b)*fn)/4
        score["informed"] += (go+fn)/4
        score["redraw"] += ((1+b)*(go+fo)+(1-b)*(gn+fn))/8
        score["swapped"] += (fo+b*go+(1-b)*gn)/4
        score["optimal"] += (max(g+b*f,(1+b)*u)+(1-b)*max(f,u))/4
        score["redraw_optimal"] += max(g+f,2*u)/4
        score["long_reads"] += n*(g+u+b*(f+u))/4
    assert score["trained"]==score["optimal"] and score["always"]==score["redraw_optimal"]
    assert score["never"]==d.values(F(1,100),4)[1]
    return dict(flags=[],controls=k,**{k:float(v) for k,v in score.items()})
