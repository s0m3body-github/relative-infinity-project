"""Local tensor response of an assumed common linear retarded propagator."""
from fractions import Fraction as F
from itertools import product
import numpy as np


def coefficients(clock,ruler):
    # h_mn = integral (A T_mn + B eta_mn Tr T) / distance, retarded.
    # From static h_00=2 clock U and h_ii=2 ruler U, no sum.
    A,B = 2*(clock+ruler),-2*ruler
    return dict(metric=(A,B),clock=(A+B)/2,ruler=-B/2,longitudinal=A+2*B,
                reaction=A/10)


def project(x,n):
    n = np.asarray(list(map(F,n)),object)
    p = np.eye(3,dtype=int)-np.outer(n,n)/(n@n)
    return p@x@p-p*(np.trace(p@x)/2)


def mean(x,directions):
    return sum(project(x,n) for n in directions)/len(directions)


def calibrate():
    axes = [(1,0,0),(0,1,0),(0,0,1)]  # antipodes share the projector
    corners = [(1,a,b) for a,b in product((-1,1),repeat=2)]
    identity = np.diag([F(1)]*3)
    basis = [np.diag(list(map(F,b))) for b in ((1,-1,0),(0,1,-1))]
    for i,j in ((0,1),(0,2),(1,2)):
        basis.append(np.outer(identity[i],identity[j])+np.outer(identity[j],identity[i]))
    # Diagonal and off-diagonal responses must be equal. The trace of the
    # projector on the five-dimensional STF space fixes that value.
    def diff(d):
        return mean(basis[0],d)[0,0]-mean(basis[2],d)[0,1]
    a,b = diff(axes),diff(corners)
    fraction = b/(b-a)
    z = coefficients(F(1),F(1))
    for x in basis+[identity]:
        y = fraction*mean(x,axes)+(1-fraction)*mean(x,corners)
        want = F(2,5)*(x-identity*np.trace(x)/3)
        if not np.array_equal(y,want):
            raise ArithmeticError("anisotropic tensor average")
    return dict(**z,axes=fraction,average=F(2,5),axis_defect=a,corner_defect=b)


def moments():
    # The archived weak binary differentiates r explicitly through order five.
    from gravity.compact_binary import binary as prior
    missing = 0
    for co,si in prior.NODES:
        for sign in (-1,1):
            n = np.array([co,sign*si,F(0)],object)
            r = prior.H**2/(1+prior.ECC*co)
            v = np.array([-sign*si,prior.ECC+co,F(0)],object)/prior.H
            moments = prior.higher_moments(n*r,v,r)
            matter = prior.MU*np.outer(v,v)
            stress = -prior.MU*np.outer(n,n)/r
            if not np.array_equal(2*prior.quadrupole(matter+stress),moments[2]):
                raise ArithmeticError("missing binding stress")
            missing = max(missing,max(abs(2*prior.quadrupole(matter)-moments[2]).flat))
    return dict(identity=True,missing=missing)
