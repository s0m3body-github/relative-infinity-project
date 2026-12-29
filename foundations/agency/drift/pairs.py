"""Record-level controls before optimizing the choice of experiment."""
from fractions import Fraction as F
from .channel import A,C,H,O,D,prior,branch,margin


def leaves(word,w,*args):
    if not word:
        yield (),w
        return
    for marks,s in branch(w,word[0],*args):
        for suffix,end in leaves(word[1:],s,*args):
            yield (marks,)+suffix,end


def laws(word,*args):
    # Condition on opposite initial actuator orientations.
    return tuple({k:sum(v) for k,v in leaves(word,tuple(int(a==i) for a in A),*args)}
                 for i in (1,-1))


def pair(word,a,g,c,r,h):
    w = prior(h)
    return (1+F(sum(abs(margin(v)) for _,v in leaves(word,w,a,g,c,r)),sum(w)*D**len(word)))/2


def record(word,w,a,g,c,r):
    return {k:sum(v) for k,v in leaves(word,w,a,g,c,r)}


def independent(a,c,r):
    # Two distinct stations with unrelated pickup orientations, one use each.
    # Integrate the second orientation before the output observation.
    w = prior()
    hits = 0
    for _,v in branch(w,"I",a,8,c,r):
        redraw = tuple(m+v[i^2] for i,m in enumerate(v))
        for _,s in branch(redraw,"O",a,8,c,r):
            hits += abs(margin(s))
    return (1+F(hits,2*sum(w)*D**2))/2


def verify(a,g,c,r):
    q,b,u,v = (F(i,8) for i in (a,g,c,r))
    tab = {}
    for h in (0,1,-1):
        for d in range(1,9):
            word = "I"+"-"*(d-1)+"O"
            mean = b**d*(abs(h) if d%2 else 1)
            x,y = pair(word,a,g,c,r,h),pair(word[::-1],a,g,c,r,h)
            if (2*x-1,2*y-1)!=(u*u*v*v*q*mean,u*u*v*v*q**(d+1)*mean):
                raise ArithmeticError("lag")
            tab[h,d] = x,y
        if pair("B",a,g,c,r,h)!=(1+u*u*v*v*q)/2:
            raise ArithmeticError("simultaneous")
    if independent(a,c,r)!=F(1,2):
        raise ArithmeticError("unmatched")
    for start in ("IO","OI"):
        word = start*3
        if len(set(tuple(sorted(t.items())) for t in laws(word,a,g,c,r)))!=1:
            raise ArithmeticError("alternating alias")
        if pair(word,a,g,c,r,0)!=F(1,2):
            raise ArithmeticError("endpoint alias")
    old = prior(1)
    x = record("O"*5,old,a,g,c,r)
    if x!=record("O"*5,old,g,a,c,r):
        raise ArithmeticError("cause")
    ix = record("II",old,a,g,c,r)
    iy = record("II",old,g,a,c,r)
    if (ix!=iy)!=(a!=g and c*r>0):
        raise ArithmeticError("input echo")
    return dict(flags=[],lag=tab,split=pair("B",a,g,c,r,0),second=independent(a,c,r),
                output_histories=len(x),separated=ix!=iy)
