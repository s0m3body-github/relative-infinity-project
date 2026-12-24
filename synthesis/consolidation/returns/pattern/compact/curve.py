"""Initial transfer only. Angles z=a+i h correspond to the project's root convention."""
import contextlib
import io
import runpy
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import branch_probe as p
from .. import moving_zeros as direct

HERE = Path(__file__).parent


def transfer(z, tol=2e-12):
    z = np.asarray(z)
    d, q = np.sin(z)/2, -1j*np.cos(z/2)*p.K
    def rhs(x, a):
        u = a.reshape(2, 2, 2, -1)
        w = (q*p.g(x))*np.array([1.,.5])[:,None,None,None]*u[:,::-1]
        w[:,1] -= 2*d*u[:,1]
        return w.ravel()
    initial = np.broadcast_to(np.eye(2)[None,:,:,None],(2,2,2,len(z))).astype(complex)
    sol = solve_ivp(rhs,(-4,4),initial.ravel(),method="DOP853",rtol=tol,atol=tol*.02,t_eval=[4.])
    if not sol.success:
        raise ArithmeticError(sol.message)
    c,o = sol.y[:,-1].reshape(initial.shape)
    v = np.exp(-8*d)
    a = o[0,0]**2*c[0,0]+o[0,1]*o[1,0]*c[1,1]*v**2
    b = o[0,0]*(o[0,1]*c[1,0]+o[1,0]*c[0,1])*v
    return a,b


def panel(j):
    angle = j*np.pi/16
    c = np.cos(angle)
    z = .245 + 1j*np.interp(j,[13,13.5,14,14.5,15],[.0655,.0719,.07666,.08013,.0825])
    for step in range(6):
        a,b = transfer(np.r_[z, z+1e-6, z-1e-6])
        val, right, left = np.split(a+b*np.tile(c,3),3)
        deriv = (right-left)/2e-6
        if step!=5:
            z -= val/deriv
    speed = np.tanh(z.imag)
    dv = (1-speed**2)*(b[:len(j)]*np.sin(angle)/deriv).imag
    return [dict(j=float(j[i]),a=float(t.real),h=float(t.imag),Q=float(4*t.real),
                 velocity=float(speed[i]),slope_per_radian=float(dv[i]),
                 inner=float(8*np.arctan(np.tan(t.real/2)*np.tanh(6*np.sin(t.real)))/2.4),
                 residual=float(abs(val[i])),derivative=float(abs(deriv[i]))) for i,t in enumerate(z)]


def probe(z):
    a,b = transfer(z, 2.e-10)
    r = np.clip(-(a*b.conj()).real/np.maximum(abs(b)**2,1e-30),-.982,-.831)
    i = int(np.argmin(abs(a+r*b)))
    f = a-.9*b
    return dict(minimum=float(abs(a[i]+r[i]*b[i])),where=[float(z[i].real),float(z[i].imag)],
                turns=float((np.unwrap(np.angle(f))[-1]-np.angle(f[0]))/(2*np.pi)),
                endpoints=[float(f[0].real),float(f[-1].real)])


def rectangle(a,b,h,k):
    corners = [a+1j*h,b+1j*h,b+1j*k,a+1j*k,a+1j*h]
    return np.concatenate([np.linspace(u,v,65) for u,v in zip(corners,corners[1:])])


def evaluate():
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        runpy.run_path(str(HERE/"branch_probe.py"),run_name="__main__")
    extra = [14+s*4.**-k for k in range(9) for s in (-1,1)]
    j = np.unique(np.r_[np.linspace(13,15,257),extra])
    rows = sum((panel(y) for y in np.array_split(j,6)),[])
    for r in rows[::32]+[rows[-1]]:
        z = r["a"]+1j*r["h"]
        r["direct_residual"] = float(abs(direct.transmit(direct.source(12,r["j"]),16,np.array([z]),1e-11)[0]))
    return dict(script=sha(HERE/"branch_probe.py"),code=sha(Path(__file__)),
        transcript=out.getvalue().splitlines(),K=float(p.K),rows=rows,
        speed14=next(r["velocity"] for r in rows if r["j"]==14.),
        max_residual=max(r["residual"] for r in rows),
        positive_slope=all(r["slope_per_radian"]>0 for r in rows),
        pilots=dict(axis=probe(1j*np.linspace(2.2,-2.2,2049)),
                    branch=probe(rectangle(.19,.30,.045,.105)),
                    left=probe(rectangle(.23,.25,.06,.07)),
                    right=probe(rectangle(.24,.26,.08,.09))))


if __name__=="__main__":
    evidence("reading",evaluate())
    verdict("diagnostic")
