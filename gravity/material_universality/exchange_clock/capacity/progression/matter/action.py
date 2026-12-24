"""Matter action in a supplied static isotropic exterior. Velocities use coordinate time."""
import math
import numpy as np

LAWS=("gr","add","smooth")


def rate(name,f,q):
    # q = squared speed of the moving particle in units of local light speed.
    z=np.sqrt(1-q)
    t=q/(1+z)
    if name=="gr":
        return f*z
    if name=="add":
        return f*z/(1+(f-1)*t)
    if name=="smooth":
        return f*z/(1+(f-1)*t*t)
    raise ValueError(name)


def flow(name,u,s):
    """Return F,G for a=GM/r^3[-F x+G (x.v)v/c²], p/mv, E/mc².

    u=GM/(rc²), s=v²/c² in isotropic coordinates. For L/m=-c²R,
    F=-R_u/M, H=M_u/M, J=2M_s/M, G=(H+JF)/(1+sJ), M=-2R_s.
    """
    if not (0<=u<2 and 0<=s<1):
        raise ValueError("outside static chart")
    b=1/(1+u/2)
    f=(1-u/2)*b
    h=(1+u/2)**2
    a=1/(1-u*u/4)
    factor=(h/f)**2
    q=s*factor
    if not q<1:
        raise ValueError("non-timelike")
    z=math.sqrt(1-q)
    t=q/(1+z)
    if name=="gr":
        P=Pt=Ptt=0.
    elif name=="add":
        P,Pt,Ptt=t,1.,0.
    elif name=="smooth":
        P,Pt,Ptt=t*t,2*t,2.
    else:
        raise ValueError(name)
    D=1+(f-1)*P
    N=D+z*(f-1)*Pt
    R=f*z/D
    M=h*h/f*N/(z*D**2)
    # First differentiate at fixed t, then add the change of t with the field.
    H=2*b+a-a*f*((P+z*Pt)/N-2*P/D)
    J=factor/z*(1/z+(f-1)*(z*Ptt/N-2*Pt/D))
    H+=s*(a+b)*J
    F=R/M*a*(1-f*P/D)+(a+b)*s
    if M<=0 or 1+s*J<=0:
        raise ArithmeticError("singular material response")
    return F,(H+J*F)/(1+s*J),M,R+s*M


def first_order(x,v,mu,c):
    """Addition minus product, to first post-Newtonian order in the Sun frame."""
    r=np.linalg.norm(x)
    return mu/(r**3*c**2)*((.5*(v@v)-mu/r)*x-(x@v)*v)


def exact_difference(name,x,v,mu,c,*,equation=flow):
    r=np.linalg.norm(x)
    u=mu/(r*c*c)
    s=(v@v)/(c*c)
    F,G,*_=equation(name,u,s)
    A,B,*_=equation("gr",u,s)
    return mu/r**3*((A-F)*x+(G-B)*(x@v)*v/(c*c))
