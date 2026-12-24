"""Initial field only. NumPy + SciPy. Exploratory, not interval arithmetic.
Saalmann arXiv:1807.00623 (2.2), (u,v)_paper=(u,-v)_draft.
lambda=-exp((-h-i*a)/2). Decay at left starts in component 1.
The right decay condition is vanishing of the propagated first component.
Ordering of the off-diagonal phase factors can be swapped by reflection.
"""
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import root
def g(x):return np.exp(-1/(1-(x/4)**2)) if abs(x)<4 else 0
K=np.sqrt(.8/quad(lambda x:g(x)**2,-4,4,epsabs=1e-14,epsrel=1e-13)[0])
def mats(p,tol=2e-10):
 a,h=p;z=(-h-1j*a)/2;d=.5j*np.sinh(2*z);q=-1j*np.cosh(z)*K
 def rhs(x,y):
  U=y.reshape(2,2,2);b=q*g(x)*np.array([1,.5])[:,None,None]
  return (d*np.array([1,-1])[None,:,None]*U+b*U[:,::-1,:]).ravel()
 C,O=solve_ivp(rhs,(-4,4),np.tile(np.eye(2,dtype=complex).ravel(),2),method='DOP853',atol=tol,rtol=tol).y[:,-1].reshape(2,2,2)
 G=np.diag(np.exp([4*d,-4*d]));return C,O,G
def det(p,theta,tol=2e-10):
 C,O,G=mats(p,tol);D=np.diag([1,np.exp(1j*theta)]);P=D@O@D.conj()
 s=(P@G@C@G@P)[0,0]
 return [s.real,s.imag]
def coeff(a,h):
 C,O,G=mats([a,h],2e-13)
 U=G@C@G
 return O[0,0]**2*U[0,0]+O[0,1]*O[1,0]*U[1,1],O[0,0]*(O[0,1]*U[1,0]+O[1,0]*U[0,1])
def y(a):
 A,B=coeff(a,0);return (-A/B).real
from scipy.optimize import minimize_scalar
if __name__=='__main__':
    print("j Q speed |F| |B| |dF/da| inner_fraction")
    p=[.24,.065]
    for j in [13,13.5,14,14.5,15,16]:
        t=j*np.pi/16
        sol=root(det,p,args=(t,1e-12),tol=1e-11)
        a,h=p=sol.x
        A,B=coeff(a,h)
        assert np.linalg.norm(sol.fun)<1e-8 and abs(A+B*np.cos(t))<1e-8
        da=1e-6
        der=(np.array(det([a+da,h],t,1e-12))-np.array(det([a-da,h],t,1e-12)))/(2*da)
        print(j,4*a,np.tanh(h),abs(A+B*np.cos(t)),abs(B),np.linalg.norm(der),
              8*np.arctan(np.tan(a/2)*np.tanh(6*np.sin(a)))/2.4)
    r=minimize_scalar(y,bounds=(.20,.26),method='bounded',options={'xatol':1e-10})
    print('candidate stationary fold a, phase index',r.x,16*np.arccos(y(r.x))/np.pi)
