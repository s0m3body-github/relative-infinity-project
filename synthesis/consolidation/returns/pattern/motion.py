"""An autonomous one-dimensional carrier. All velocities and phases are read after updating."""
import sys
from pathlib import Path
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict

D = ["0","third","1"]
ANGLES = ["0.35","0.60","0.85"]
MESH = ["24","48","96"]
IMPULSES = ["-0.55","-0.4","-0.1","0","0.1","0.4","0.55"]
CASES = ["branch/"+k for k in IMPULSES]+[mode+"/"+k for mode in ("push","turn","swap","undo")
         for k in ("-0.4","0.4")]+["free/0","free/0.4"]
GRID = dict(law=D,angle=ANGLES,case=CASES,resolution=MESH)


def fraction(key):
    return 1/3 if key=="third" else float(key)


def grid(n,L):
    return np.arange(-L*n,L*n+1)/n


def profile(x,a,s,d):
    # At t=0 only. Q=4a fixes the same conserved amount throughout a branch.
    g = np.hypot(1.,s)
    scale = 1+2*d*s*s
    alpha = a*scale
    if not 0<alpha<np.pi/2:
        raise ValueError("outside positive clock branch")
    r = np.sin(alpha)*g*x
    phi = np.arctan(np.tan(alpha/2)*np.tanh(r))
    w = np.sqrt(2/scale)*np.sin(alpha)/np.sqrt(np.cosh(2*r)+np.cos(alpha))
    z = w*np.exp(1j*(s*np.cos(alpha)*x+4*d*s*g*phi/scale))
    return np.array([z*np.sqrt(g+s)*np.exp(1j*phi),z*np.sqrt(g-s)*np.exp(-1j*phi)])


def stepper(n,d,mass=1.,strength=1.,reverse=False):
    # Palindromic exact subflows. During a stream each port moves by one cell.
    dx = -1 if reverse else 1
    half = .5*dx/n
    c,y = np.cos(mass*half),-1j*np.sin(mass*half)
    def phase(z):
        if not strength:
            return z
        rho = z.real*z.real+z.imag*z.imag
        return z*np.exp((1j*half*strength)*(d*rho+(1-d)*rho[::-1]))
    def mix(z):
        return c*z+y*z[::-1]
    def step(z):
        z = mix(phase(z))
        z = np.stack([np.roll(z[0],dx),np.roll(z[1],-dx)])
        return phase(mix(z))
    return step


def derivative(z,h):
    return sum(c*(np.roll(z,-j,axis=-1)-np.roll(z,j,axis=-1))
               for j,c in enumerate((0.,.75,-.15,1/60)) if j)/h


def fields(z,h,d,mass=1.,strength=1.):
    rho = abs(z)**2
    R,L = rho
    p,q = (z.conj()*derivative(z,h)).imag
    weight = 2*(z[0].conj()*z[1]).real
    energy = p-q+mass*weight-strength*((1-d)*R*L+.5*d*(R*R+L*L))
    return dict(Q=R+L,current=R-L,P=p+q,flux=p+q-strength*d*(R*R-L*L),
                E=energy,weight=weight)


def observe(x,z,d,mass=1.,strength=1.):
    h = float(x[1]-x[0])
    f = fields(z,h,d,mass,strength)
    out = {k:float(np.sum(y)*h) for k,y in f.items()}
    for key,tag in (("Q","centre"),("E","X")):
        out[tag] = float(h*np.sum(x*f[key])/out[key])
    out.update(width=float(np.sqrt(h*np.sum((x-out["centre"])**2*f["Q"])/out["Q"])),
               edge=float(h*np.sum(f["Q"][abs(x)>x[-1]-3])/out["Q"]))
    return out


def clock(x,z,pos):
    # Cubic sampling of the two ports at the measured centre of conserved amount.
    i = int(np.searchsorted(x,pos))-1
    if not 1<=i<len(x)-2:
        raise ArithmeticError("clock left domain")
    f = (pos-x[i])/(x[i+1]-x[i])
    return z[:,i-1:i+3]@np.array([-f*(f-1)*(f-2)/6,(f+1)*(f-1)*(f-2)/2,
                                     -(f+1)*f*(f-2)/2,(f+1)*f*(f-1)/6])


def overlap(a,b):
    return float(abs(np.vdot(a,b))/np.sqrt(np.vdot(a,a).real*np.vdot(b,b).real))


def turning(z,x,mode):
    if mode=="undo":
        return z[::-1].conj()
    if mode=="swap":
        return -1j*z[::-1]
    if mode=="turn":
        h = x[1]-x[0]
        p = np.sum((z.conj()*derivative(z,h)).imag)/np.sum(abs(z)**2)
        return z*np.exp(-2j*p*x)
    raise ValueError(mode)


def prepare(x,a,s,d,mode):
    z = profile(x,a,s,d)
    if mode=="push":
        # Set only the impulse per unit conserved amount, no moving envelope.
        w = observe(x,z,d)
        z = profile(x,a,0.,d)*np.exp(1j*x*w["P"]/w["Q"])
    return z


def run(law,angle,case,resolution,duration=44):
    a,d,n = float(angle),fraction(law),int(resolution)
    mode,raw = case.split("/")
    s = float(raw)
    x = grid(n,duration+50)
    launch = prepare(x,a,s,d,mode)
    z = launch.copy()
    dynamic = mode in ("turn","swap","undo")
    strength = float(mode!="free")
    step = stepper(n,d,strength=strength)
    def read():
        return observe(x,z,d,strength=strength)
    before = read()
    reference = clock(x,z,before["centre"])
    trace,signals,jump = [],[],{}
    for k in range(n*duration+1):
        if dynamic and k==n*duration//2:
            pre = read()
            z = turning(z,x,mode)
            post = read()
            jump = {key:post[key]-pre[key] for key in ("P","E","Q","current")}
            reference = clock(x,z,post["centre"])
        if k%(n//2)==0:
            w = read()
            trace.append(w)
            signals.append(np.vdot(reference,clock(x,z,w["centre"])))
        if k<n*duration:
            z = step(z)
    after = trace[-1]
    start = duration if dynamic else duration//2
    t = np.arange(len(signals))[start:]/2
    def slope(a):
        return float(np.polyfit(t,a,1)[0])
    def series(key):
        return [r[key] for r in trace[start:]]
    speeds = {k:slope(series(k)) for k in ("X","centre")}
    sig = np.asarray(signals[start:])
    phase = -np.unwrap(np.angle(sig))
    rate = slope(phase)
    g = np.hypot(1.,s)
    endtarget = launch[::-1].conj() if mode=="undo" else launch
    goal = profile(x,a,s,d) if mode!="branch" else profile(x-after["centre"],a,s,d)
    def error(key):
        return max(abs(w[key]-before[key]-(jump.get(key,0.) if i>=duration else 0.))
                   for i,w in enumerate(trace))
    record = dict(parameters=dict(law=law,angle=angle,case=case,resolution=resolution),
        source=sha(Path(__file__)),duration=duration,initial=before,end=after,jump=jump,
        initial_current=before["current"]/before["Q"],P=before["P"],speed=speeds["centre"],
        energy_speed=speeds["X"],rate=rate,rest=np.cos(a),contrast=float(min(abs(sig))/abs(signals[0])),
        phase_residual=float(np.max(abs(phase-phase.mean()-rate*(t-t.mean())))),
        charge_error=error("Q"),energy_error=error("E"),momentum_error=error("P"),
        edge=max(w["edge"] for w in trace),width=after["width"]/before["width"],
        reunion=overlap(z,endtarget),coherent=overlap(z,goal),
        speed_error=speeds["centre"]-s/g if mode=="branch" else None,
        clock_error=rate-np.cos(a*(1+2*d*s*s))/g if mode=="branch" else None)
    if not np.isfinite([rate,record["width"],record["coherent"]]).all():
        raise ArithmeticError("invalid evolution")
    return record


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
