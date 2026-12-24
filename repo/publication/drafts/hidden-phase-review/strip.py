"""Cover two parallel log-speed intervals. Standard library only."""
from fractions import Fraction
from itertools import product


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def progress(U,V,h,limit=4096):
    """Return achieved progress, pure counts and a bound on missed progress.

    With Fraction inputs, one period of the fractional parts is exact.
    Float inputs use a finite search and the analytic tail, subject to roundoff.
    """
    require(U >= V > 0 and h >= 0, "strip widths")
    rho = V/(U+V)
    pure = U*rho
    if h >= V:
        return V, 0, 0, 0
    if 2*h <= V:
        return pure, -1, -1, 0
    if h >= (U+V)/4:
        return h, 0, 0, 0
    exact = isinstance(rho,Fraction)
    length = rho.denominator if exact else limit
    best,n,m = pure,-1,-1
    gain = (2*h-V)*rho
    for k in range(1,length+1):
        a = int(k*rho)
        b = k-1-a
        cap = min(h+(a*U+b*V)/2,(b+1)*V,(a+1)*U)
        if cap/k > best:
            best,n,m = cap/k,a,b
        if best >= pure+gain/(k+1):
            return best,n,m,0
    return best,n,m,0 if exact else max(0,pure+gain/(length+1)-best)


def counterexample():
    # Earlier search imposed n=m. All equal blocks here lose to pure coverage.
    u,v,h = map(Fraction,(20,13,7))
    pure = u*v/(u+v)
    same = max(min(h+j*(u+v)/2,(j+1)*v)/(2*j+1) for j in range(34))
    actual,n,m,_ = progress(u,v,h)
    unequal = (h+(5*u+7*v)/2)/13
    require(same<=pure<unequal<=actual and m!=n, "asymmetric regression")
    return dict(pure=str(pure),equal=str(same),witness=str(unequal),best=str(actual),n=n,m=m)


def checks(part, count):
    """Compare with exact graph colourings and finite prefix covers on integer cells."""
    from chromatic import solve
    tally = dict(triples=0, graphs=0, blocks=0, joined=0)
    example = None
    triples = [(u,v,h) for u in range(1,21) for v in range(1,u+1) for h in range(0,u+2)]
    for u,v,h in triples[part::count]:
        U,V,H = map(Fraction,(u,v,h))
        P,n,m,tail = progress(U,V,H)
        require(tail==0,"exact period")
        pure = U*V/(U+V)
        tally["triples"] += 1
        require(max(pure,min(V,H))<=P<=V, "elementary bounds")
        if P>max(pure,min(V,H)):
            tally["joined"] += 1
            if example is None:
                example = dict(U=u,V=v,h=h,n=n,m=m,progress=str(P),separate=str(pure))
        # Check the periodic construction with exact rational endpoints.
        if n>=0 and h<v:
            gap = max(H-V,min(U-H,(m*V-n*U)/2))
            x,y = gap+n*U,m*V
            end = (n+m+1)*P
            require(0<=end+gap-x<=U and 0<=end-y<=V,"period capacities")
            require(max(end+gap-y,end-x)<=H,"period cross distances")
        # Each block vector includes the discrepancy term after the last mixed label.
        if v/2 < h < v:
            for a,b in product(range(13),repeat=2):
                cap = min(H+(a*U+b*V)/2,(b+1)*V,(a+1)*U)
                require(cap <= (a+b+1)*P,("block upper bound",u,v,h,a,b,cap,P))
                tally["blocks"] += 1
        if u>8:
            continue
        reachable = {(0,0)}
        first = {}
        for step in range(1,17):
            new = set()
            for x,y in reachable:
                new.update(((x+u,y),(x,y+v)))
                if abs(x-y)<h:
                    new.add((min(x+u,y+h),min(y+v,x+h)))
            reachable = new
            best = max(min(p) for p in reachable)
            for length in range(1,min(8,best)+1):
                first.setdefault(length,step)
        for length in range(1,9):
            # Two vertices per unit interval. Furthest distance between cells
            # is the difference of indices plus one, including cross pairs.
            def adjacent(i,j):
                a,x = divmod(i,length)
                b,y = divmod(j,length)
                return abs(x-y)+1 > (h if a!=b else (u,v)[a])
            graph = [{j for j in range(2*length) if adjacent(i,j)} for i in range(2*length)]
            exact = solve(graph)
            require(exact["count"]==first[length],("prefix vs colouring",u,v,h,length,first,exact))
            tally["graphs"] += 1
    return dict(tally=tally,example=example,regression=counterexample())


if __name__=="__main__":
    print(checks(0,1))
