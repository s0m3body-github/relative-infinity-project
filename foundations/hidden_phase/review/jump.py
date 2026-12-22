"""Exact algebra controls for the proposed uniform aperture proof.

Rational complex arithmetic. These tests do not check Hardy-space convergence.
"""
from fractions import Fraction as Q
from itertools import product


class Z(tuple):
    def __new__(cls,x=0,y=0):
        return x if isinstance(x,cls) else tuple.__new__(cls,(Q(x),Q(y)))
    def __add__(self,z):
        x,y = Z(z)
        return Z(self[0]+x,self[1]+y)
    __radd__ = __add__
    def __neg__(self):
        return Z(-self[0],-self[1])
    def __sub__(self,z):
        return self + (-Z(z))
    def __rsub__(self,z):
        return Z(z) + (-self)
    def __mul__(self,z):
        x,y = Z(z)
        a,b = self
        return Z(a*x-b*y,a*y+b*x)
    __rmul__ = __mul__
    def __truediv__(self,z):
        z = Z(z)
        x,y = self*z.bar()
        return Z(x/z.norm2(),y/z.norm2())
    def bar(self):
        return Z(self[0],-self[1])
    def norm2(self):
        return self[0]**2+self[1]**2


def mul(A,B):
    return [[sum((A[i][k]*B[k][j] for k in range(2)),Z())
             for j in range(2)] for i in range(2)]


def check_jump(w,r):
    a = 1+w*r.norm2()
    if a<=0:
        raise ArithmeticError("inadmissible")
    lower = lambda x:[[Z(1),Z()],[x,Z(1)]]
    upper = lambda x:[[Z(1),x],[Z(),Z(1)]]
    diag = lambda x,y:[[Z(x),Z()],[Z(),Z(y)]]
    u,l = r.bar(),r*w
    jump = [[Z(a),u],[l,Z(1)]]
    if mul(upper(u),lower(l))!=jump or mul(
            mul(lower(l/a),diag(a,1/a)),upper(u/a))!=jump:
        raise ArithmeticError("triangular factors")
    # Hermitian part of J diag(1,|w|) and its unweighted adverse control.
    det = lambda h:a*h-((u*h+l.bar())/2).norm2()
    if det(abs(w)) != (w if w>0 else abs(w)*a):
        raise ArithmeticError("weighted determinant")
    return det(1)<0


def check_pole(w,q,d):
    # The normalized coefficients include the infinite-residue case d=0.
    z = w-w.bar()
    p = q.norm2()/(4*w[1]**2)
    D = Z(d*d)+w*p
    a = w*z*p/D
    b = -q.bar()*d/D
    if a*d != w*q*b/z or b*d != -q.bar()*(Z(1)-a/z):
        raise ArithmeticError("scaled pole system")
    tail = Z(1)-a/w
    if tail != (Z(d*d)+w.bar()*p)/D or tail.norm2()!=1:
        raise ArithmeticError("tail phase")


def check_origin(w,r,row,y):
    # r includes the oscillatory factor. Approach zero only from the upper half-plane.
    u,v = row
    a = 1+w*r.norm2()
    top = u*a+v*r*w
    bottom = u*r.bar()+v
    jump = top-u
    if jump != r*w*bottom or jump/w != r*bottom:
        raise ArithmeticError("first column cancellation")
    if (top-r*w*v)/a != u or (v+top*r.bar())/a != bottom:
        raise ArithmeticError("exterior system")
    den = Z(w,-y)
    change = jump/den-r*bottom
    if change != r*bottom*Z(0,y)/den:
        raise ArithmeticError("vertical Cauchy difference")
    if change.norm2() != r.norm2()*bottom.norm2()*y*y/(w*w+y*y):
        raise ArithmeticError("weighted kernel")
    return jump != r*w*v


def check_dressing(w,p,d,delta):
    # Directly reinsert the transformed residues in the original limiting equations.
    q = p/(delta*delta)
    z = w-w.bar()
    lower = Z(1)/delta.bar()
    radius = q.norm2()/(4*w[1]**2)
    D = Z(d*d)+w*radius
    if D[0]<=0:
        raise ArithmeticError("scaled determinant")
    a,b = w*z*radius/D,-q.bar()*d/D
    if d*a*delta != w*p*(b/z)/delta:
        raise ArithmeticError("upper dressing")
    if d*b/lower != -p.bar()*(Z(1)-a/z)*lower:
        raise ArithmeticError("lower dressing")
    if not d and (b!=Z() or a!=z):
        raise ArithmeticError("infinite residue")


def main():
    jumps=adverse=poles=origin=wrong_side=dressed=0
    for w,r in product(map(Q,("-9","-1","-.1",".1","1","9","64")),
                       (Z(),Z("0.1","0.1"),Z(".24","-.2"),Z("1","2"),Z("9"))):
        if 1+w*r.norm2()<=0:
            continue
        adverse+=int(check_jump(w,r))
        jumps+=1
        for row,y in product(((Z(1),Z()),(Z(1,-2),Z(3,5)),(Z(),Z(2))),
                             map(Q,("1e-12",".001","1","100"))):
            wrong_side+=int(check_origin(w,r,row,y))
            origin+=1
    for w,q,d in product((Z(".94",".23"),Z("1.1",".25")),
                         (Z(),Z(1),Z(0,1),Z(".6","-.8"),Z(-4,3)),
                         map(Q,("0","1e-20",".2","1"))):
        if not d and not q.norm2():
            continue
        check_pole(w,q,d)
        poles+=1
        for delta in (Z(1),Z(".5","-.2"),Z("2","1.1")):
            check_dressing(w,q,d,delta)
            dressed+=1
    if not adverse or not wrong_side:
        raise ArithmeticError("missing adverse test")
    print("Factorizations",jumps,"unweighted failures",adverse,"scaled poles",poles)
    print("First column",origin,"wrong-side failures",wrong_side,"dressed systems",dressed)
    print("Jump and residue algebra passed")


if __name__=="__main__":
    main()
