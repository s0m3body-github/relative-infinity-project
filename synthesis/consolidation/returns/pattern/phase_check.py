"""Run python phase_check.py with NumPy. No external files required.
Separation 12 only. Does not evolve any frozen preparation.
All detector outputs are percentage points of total intensity 2.4.
"""
import numpy as np

def bump(x,m):
    f=np.zeros_like(x)
    j=abs(x)<4
    f[j]=np.exp(-1/(1-(x[j]/4)**2))
    return f*np.sqrt(.8*m/np.sum(f*f))

def linear(m):
    # v(x,t)=u(-x,t) by mirror symmetry. Propagate central and outer
    # packets independently using the exact exponential at each Fourier k.
    n=m*2048
    x=(np.arange(n)-n//2)/m
    k=2*np.pi*np.fft.fftfreq(n,1/m)
    w=np.hypot(1,k)
    F=np.fft.fft(bump(x,m))
    outer=np.cos(12*k)
    idx=(-np.arange(n))%n
    def read(t):
        G=F*(np.cos(w*t)-1j*np.sin(w*t)*(1+k)/w)
        u,v=np.fft.ifft([G,G*outer])
        z=2*u.conj()*v
        Y=np.array([abs(u)**2+abs(v)**2,z.real,-z.imag])
        Y+=Y[:,idx]
        R=np.cumsum(Y,1)-Y*.5
        return ((R[:,24*m:]-R[:,:-24*m])*(100/(2.4*m)))[:,n//2-12*m:]
    return read

def bounds(A):
    r=A[:,1:]
    R=np.linalg.norm(r[0])
    e=r[0]/R
    p=np.array([-e[1],e[0]])
    print('radii',np.linalg.norm(r,axis=1),'orthogonal phase',p)
    print('opposite readings',A[:,0,None]+(r@p)[:,None]*[1,-1])
    # Explicit separated phase vectors. Different first levels differ by
    # 2.11. At inner levels both branches are distinguishable at t=400.
    points=[]
    for j in np.arange(14)-6.5:
        q=2.11*j/R
        for sign in ([1,-1] if abs(j)<=3.5 else [1]):
            points.append(q*e+sign*np.sqrt(1-q*q)*p)
    y=np.array(points)@r[:2].T
    sep=min(np.max(abs(a-b)) for i,a in enumerate(y) for b in y[:i])
    # Arc length in output sup norm bounded by total variation in the
    # two rotated input coordinates times the two maximum coefficients.
    length=4*(max(abs(r@e))+max(abs(r@p)))
    print('packing, minimum separation, length bound, 32-label error incl 0.05',
          len(y),sep,length,length/64+.05)
    assert sep>2.1 and length/64+.05<1
    return p

def nonlinear(m):
    # Symmetric splitting of nonlinear phase, local mixing and translation.
    # Only for phases 0 and pi, opposite signs in the two rows.
    n=192*m
    x=(np.arange(n)-n//2)/m
    f=bump(x,m)
    u=f+np.array([[.5],[-.5]])*(np.roll(f,12*m)+np.roll(f,-12*m))
    idx=(-np.arange(n))%n
    def local(u,h):
        u=u*np.exp(.5j*h*abs(u[:,idx])**2)
        u=np.cos(h)*u-1j*np.sin(h)*u[:,idx]
        return u*np.exp(.5j*h*abs(u[:,idx])**2)
    u=local(u,.5/m)
    for k in range(1,66*m+1):
        u=np.roll(u,1,axis=1)
        if k>=65*m and k%(m//8)==0:
            # Final local half-step preserves total density at each site.
            rho=abs(u)**2+abs(u[:,idx])**2
            def detector(pos):
                a=rho[:,abs(x-pos)<=12]
                return (a.sum(axis=1)-.5*(a[:,0]+a[:,-1]))*(100/(2.4*m))
            print(m,k/m,detector(0),detector(16))
        u=local(u,1/m)

if __name__=='__main__':
    for m in [16,32,64]:
        D=linear(m)
        A=np.array([D(t)[:,0] for t in (200,400,600,800)])
        print(m,A)
    p=bounds(A)
    D=linear(8)
    def score(t):
        a,b=D(t)[1:]
        s=abs(p[0]*a+p[1]*b)
        return s.max(),t,s.argmax()/8
    print('best integer scan',max(score(t) for t in range(201,801)))
    D=linear(32)
    print('refined central search',max((abs(p@D(t)[1:,0]),t)
          for t in np.arange(403,411,.01)))
    for m in [16,32,64]:
        nonlinear(m)
    for q,v in [(.251682199,.367431597),(.25864,.25806)]:
        a=q/4
        print('ideal Q at radii 32,24',8*np.arctan(np.tan(a/2)*
              np.tanh(np.array([32,24])*np.sin(a)/np.sqrt(1-v*v))))
