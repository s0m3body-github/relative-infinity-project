"""A classical record, an early script and a quantum system that may return."""
from itertools import product
from math import hypot, sqrt
from .. import delay as d
from ..replay import same

PARTS = [str(i) for i in range(101)]
MODES = ("keep","fresh","repeat","write","best_write","return")
B = 2*sqrt(2)
SIGNS = (-1,1)


def limits(q,w):
    a,b,c = w,(1-w)*q,(1-w)*(1-q)
    h = hypot(a,c)
    eta = a/h if h else 0.
    kept = B*(b+h)
    record = B*hypot(a+b,c)
    prior = B*hypot(w,1-w) if w<.5 else 2.
    local = B*b+2*(a+c) if a>c else kept
    early = B*(q+(1-q)*hypot(w,1-w))
    return dict(w=w,q=q,eta=eta,record=record,prior=prior,local_first=local,
                split=max(record,prior),broad=max(record,local),kept=kept,early=early)


def axis(q,eta):
    v=max(eta,q/hypot(q,1-q))
    return v,sqrt(max(0,1-v*v))


def expected(q,eta,mode):
    f = sqrt(1-eta*eta)
    v,u = axis(q,eta)
    later = {"keep":q+(1-q)*f,"fresh":0.,"repeat":q*eta,
             "write":q*eta+(1-q)*f,"best_write":q*v+(1-q)*u,
             "return":q+(1-q)*f}
    return B*eta,B*later[mode]


def kraus(eta,r,D):
    a,b = sqrt((1+eta)/2),sqrt((1-eta)/2)
    return d.linear((a+b)/2,d.I,r*(a-b)/2,D)


def effects(q,eta,mode,x,z,r):
    D,H,L = (d.Z,d.X)[x],(d.X,d.Z)[x],(d.Z,d.X)[z]
    K = kraus(eta,r,D)
    E = d.mul(K,K)
    if mode=="fresh":
        # Discard the system and read an independent maximally mixed spin.
        for s in SIGNS:
            yield s,.5,E
    elif mode=="repeat":
        yield r,1.,E
    elif mode=="best_write":
        # Joint POVM on the input. Summing out m,n must give the first effect E.
        v,u = axis(q,eta)
        for m,n in product(SIGNS,repeat=2):
            weight = (1+r*m*eta/v if v else 1.)/4
            yield m if x==z else n,weight,d.proj(1,d.linear(m*v,D,n*u,H))
    elif mode in ("write","keep","return"):
        # A swap out followed by a swap back is the identity on the incoming spin.
        # The return row tests observational equivalence, not an observable location.
        for n in SIGNS:
            P=d.proj(n,H if mode=="write" else L)
            yield r if mode=="write" and x==z else n,1.,d.mul(d.mul(K,P),K)
    else:
        raise ValueError(mode)


def direct(q,eta,mode):
    p=a=b=change=0.
    for x,z,y in product(range(2),repeat=3):
        W = d.linear(2/B,d.Z,(-1)**y*2/B,d.X)
        mass = (q if x==z else 1-q)/4
        for r in SIGNS:
            E = d.linear(.5,d.I,r*eta/2,(d.Z,d.X)[x])
            total = [0.]*4
            for s,k,F in effects(q,eta,mode,x,z,r):
                for i in range(4):
                    total[i]+=k*F[i]
                for v in SIGNS:
                    prob = k*sum(t*u for t,u in zip(F,d.proj(v,W)))/2
                    if prob < -1e-14:
                        raise ArithmeticError("negative mass")
                    p+=mass*prob
                    a+=4*mass*prob*r*v*(-1)**(x*y)
                    b+=4*mass*prob*s*v*(-1)**(z*y)
            change=max(change,max(abs(t-u) for t,u in zip(E,total)))
    same(p,1.)
    same([a,b],list(expected(q,eta,mode)))
    if change>1e-12:
        raise ArithmeticError("first effect changed")
    return dict(first=a,second=b,prob=p,change=change)


def scripted(w):
    # First sign always +. The right operators are Z,X. A partially entangled pair.
    m=min(1.,sqrt(2)*w/hypot(w,1-w))
    u,v=sqrt((1+m)/2),sqrt((1-m)/2)
    t=2*u*v
    a=b=0.
    for x,z,y in product(range(2),repeat=3):
        L=d.linear(1/hypot(1,t),d.Z,(-1)**z*t/hypot(1,t),d.X)
        for s,r in product(SIGNS, repeat=2):
            M=d.mul(d.mul(d.proj(s,L),(u,0.,0.,v)),d.proj(r,(d.Z,d.X)[y]))
            p=sum(i*i for i in M)/8
            a+=4*p*r*(-1)**(x*y)
            b+=4*p*s*r*(-1)**(z*y)
    same(w*a+(1-w)*b, limits(.5,w)["prior"])
    return dict(first=a,second=b)


def score(row,w):
    return w*row["first"]+(1-w)*row["second"]


def trial(part):
    q=int(part)/100
    weights = [j/100 for j in range(101)]+[1/3]
    rows = [limits(q,w) for w in weights]
    for r in rows:
        a,b,c = r["w"],(1-r["w"])*q,(1-r["w"])*(1-q)
        for mode,eta,key in (("keep",r["eta"],"kept"),("keep",min(r["eta"],1/sqrt(2)),"local_first"),
                             ("write",(a+b)/hypot(a+b,c),"record")):
            same(score(direct(q,eta,mode),a),r[key])
        if r["kept"]+1e-12<max(r["broad"],r["split"]) or r["early"]+1e-12<r["kept"]:
            raise ArithmeticError("nesting")
    old=rows[50]
    for key,m in (("record","record"),("kept","retained"),("early","early")):
        same(old[key],d.limits(q)[m])
    records={}
    for tag,eta in (("fixed",.8),("old",old["eta"]),("primary",rows[-1]["eta"]),
                    ("strong",rows[47]["eta"]),("blind",0.),("sharp",1.)):
        records[tag]={m:direct(q,eta,m) for m in MODES}
    g=float(d.quality(2))
    def margin(r,k,key):
        return r["kept"]*float(d.quality(k))-r[key]
    sweep={}
    for k in d.learn.K:
        sweep[str(k)]={}
        for key in ("split","broad"):
            best=max(rows,key=lambda r:margin(r,k,key))
            sweep[str(k)][key]=dict(w=best["w"],margin=margin(best,k,key),
                                    primary=margin(rows[-1],k,key),strong=margin(rows[47],k,key))
    return dict(q=q,primary=rows[-1],strong=rows[47],
                old=dict(**old,beats_record=g*old["kept"]>old["record"],
                         early_beats_kept=g*old["early"]>old["kept"]),
                scripts=scripted(q),records=records,grid=sweep)


def review(rows):
    best={}
    for k in d.learn.K:
        best[str(k)]={}
        for claim in ("split","broad"):
            z=max(rows.values(),key=lambda r:r["grid"][str(k)][claim]["margin"])
            best[str(k)][claim]=dict(q=z["q"],**z["grid"][str(k)][claim])
    return dict(flags=[],primary=rows["50"]["primary"],strong=rows["50"]["strong"],
                fixed=rows["50"]["records"]["fixed"],grid=best,
                old={p:rows[p]["old"] for p in ("30","50","72")})


if __name__ == "__main__":
    print(review({p:trial(p) for p in PARTS}))
