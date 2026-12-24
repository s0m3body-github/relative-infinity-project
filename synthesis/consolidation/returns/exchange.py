"""An analytic thought experiment. Time is in inverse resting angular frequency."""
import numpy as np
from scipy.linalg import expm


def ports(n,seed):
    rng = np.random.default_rng(seed)
    u = rng.normal(size=(n,2))+1j*rng.normal(size=(n,2))
    p = rng.random(n)
    return u/np.linalg.norm(u,axis=1)[:,None],p/p.sum()


def directions(u):
    a,b = u.T
    z = a.conj()*b
    return np.column_stack((2*z.real,2*z.imag,abs(a)**2-abs(b)**2))


def drift(u,p):
    return np.asarray(p)@directions(u)


def generator(u,p,coupled=True):
    # No velocity or geometry is used in this update. The sign of a swap
    # follows from the oriented area of the two input columns.
    p = np.asarray(p)
    if np.min(p)<0 or abs(sum(p)-1)>1.e-12 or not np.allclose(np.linalg.norm(u,axis=1),1):
        raise ValueError("ports must be normalized")
    a,b = u.T*np.sqrt(p)
    f = np.outer(a,b)-np.outer(b,a)
    if not coupled:
        f.fill(0.)
    return 2*np.block([[f.real,f.imag],[f.imag,-f.real]])


def frequency(g):
    return float(np.linalg.svd(g,compute_uv=False)[0])


def area(axes,rates):
    k = axes.T@(np.asarray(rates)[:,None]*axes)
    return float((np.trace(k)**2-np.trace(k@k))/2)


def split_error(u,p):
    # Split the first amplitude reversibly and test every original input.
    n = len(p)
    L = np.zeros((n+1,n))
    L[0,0],L[n,0] = .6,.8
    L[1:n,1:] = np.eye(n-1)
    lift = np.kron(np.eye(2),L)
    new = generator(np.vstack([u,u[0]]),(L*L)@p)
    return float(np.linalg.norm(new@lift-lift@generator(u,p)))


def swap():
    # Two distinct +z ports and one -z. Initial unit amplitude on -z.
    u = np.asarray([[1.,0.],[1.,0.],[0.,1.]],complex)
    p = np.array([.32,.18,.50])
    q = np.array([.18,.32,.50])
    first,second = (expm(np.pi/2*generator(u,w)) for w in (p,q))
    state = np.eye(6)[2]
    mid = first@state
    # Extra apparatus operation, not a free correction of the clock.
    T = np.eye(3)
    T[:2,:2] = np.array([[24.,-7.],[7.,24.]])/25
    final = [first@mid,second@mid,second@np.kron(np.eye(2),T)@mid]
    a,b,c = [float(state@v) for v in final]
    return dict(fixed=a,changed=b,carried=c,untouched=float(final[1][:2]@final[1][:2]),
                drift=float(max(np.linalg.norm(drift(u,w)) for w in (p,q))),
                norm_error=float(max(abs(x@x-1) for x in final)))


def check():
    # Exact identities are primary. These examples catch normalization,
    # complex-conjugation, orientation and subdivision mistakes.
    worst = dict(norm=0.,speed=0.,split=0.,signed_area=0.,return_phase=0.)
    for n in (2,3,4,8,16):
        for seed in range(24):
            u,p = ports(n,n*1000+seed)
            g = generator(u,p)
            v = drift(u,p)
            w = frequency(g)
            # Launch a participating component by applying the generator.
            x = g[:,0]/np.linalg.norm(g[:,0])
            y = expm(np.pi*g/w)@x
            axes = directions(u)
            rates = p*np.where(np.arange(n)%2==0,-1.,1.)
            kernel = abs(u.conj()@u.T)**2
            # 4 times overlap times nonoverlap, summed over distinct pairs.
            coupled = 2*rates@(kernel*(1-kernel))@rates
            for key,err in (("norm",y@y-1),("speed",w*w+v@v-1),("split",split_error(u,p)),
                            ("signed_area",area(axes,rates)-coupled),
                            ("return_phase",np.linalg.norm(x+y))):
                worst[key] = max(worst[key],abs(float(err)))
    if max(worst.values())>1.e-11:
        raise ArithmeticError(worst)
    return dict(max_errors=worst,switch=swap(),examples=120)


if __name__=="__main__":
    from rip_queue.science import evidence,verdict
    evidence("reading",check())
    verdict("diagnostic")
