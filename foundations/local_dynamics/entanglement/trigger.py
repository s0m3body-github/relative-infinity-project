"""Check the readout prediction with the full counter-rotating drive."""
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import jv
from gravity.quantum_exchange.triangle.full_controller.dynamics import Circuit, J, OMEGA
from .batch import main
from .figure import read_xy
from .loop import population, purity, measurements

PHI = math.pi/2
TIMES = np.arange(0,601,5)


def packet_evolution(n, phase, mhz, dt, times):
    c = Circuit(n)
    kind = "fixed" if phase=="fixed" else "locked"
    alpha = 0 if phase=="fixed" else int(phase)*math.pi/4
    # Circuit order is site, A, B. Keep pump states and place the photon on Q3.
    state = c.packet(PHI,kind,alpha).reshape(3,-1)[[1,2,0]].ravel()
    assert np.all(c.site[state!=0]==3)
    scale = mhz/4
    h = c.matrix*c.radius
    diag = h.diagonal()
    h *= scale
    h.setdiag(diag)
    radius = c.radius + 4*J*(scale-1)
    h = h/radius
    # Tail bound from |J_p(z)| <= (|z|/2)^p/p! and a geometric majorant.
    z = radius*dt
    p = max(2,math.ceil(z))
    while (math.log(2)+(p+1)*math.log(z/2)-math.lgamma(p+2)
           -math.log1p(-z/(2*(p+2)))) > math.log(1e-16):
        p += 1
    coeff = jv(np.arange(p+1),z)*(-1j)**np.arange(p+1)
    coeff[1:] *= 2
    data = []
    step = 0
    for t in times:
        if not float(t/dt).is_integer():
            raise ValueError("Invalid clock")
        while step < round(t/dt):
            x,y = state,h@state
            state = coeff[0]*x + coeff[1]*y
            for b in coeff[2:]:
                x,y = y,2*(h@y)-x
                state += b*y
            step += 1
        psi = state.reshape(3,-1).copy()
        psi[2] *= np.exp(1j*OMEGA*t)
        data.append(psi @ psi.conj().T)
    data = np.array(data)
    if abs(data.trace(axis1=1,axis2=2)-1).max() > 5e-10:
        raise ValueError("Norm drift")
    return data


def driven(phase,mhz,times):
    # Independent prescribed classical modulation, no pump degrees of freedom.
    alpha = int(phase)*math.pi/4
    def rhs(t,state):
        a,b = 2*np.exp(1j*OMEGA*t)*np.cos(OMEGA*t-np.array([alpha,alpha-PHI]))
        x,y,z = state
        return -1j*(J*mhz/4)*np.array([y+b.conjugate()*z,x+a.conjugate()*z,b*x+a*y])
    sol = solve_ivp(rhs,(0.,float(times[-1])),[0j,0j,1+0j],method="DOP853",
                    atol=5e-13,rtol=5e-12,t_eval=times)
    if not sol.success:
        raise ValueError(sol.message)
    w = sol.y.T
    return w[:,:,None]*w[:,None,:].conj()


def run(n,phase,mhz,dt):
    data = packet_evolution(int(n),phase,float(mhz),float(dt),TIMES)
    return dict(re=data.real.tolist(),im=data.imag.tolist())


def reduce(rows):
    states = {k:np.asarray(v["re"])+1j*np.asarray(v["im"]) for k,v in rows.items()}
    p,q = read_xy(TIMES[1:-1],0,0,2,60)
    valid = np.isfinite(p)&np.isfinite(q)
    def score(rho):
        pre = population(rho)[1:-1]
        def errors(y,x):
            d = y-x
            return [float(np.sqrt(np.mean(d[m]**2))) for m in
                    (valid, valid&(TIMES[1:-1,None]<=300), valid&(TIMES[1:-1,None]>300))]
        return dict(population=errors(pre,p),purity=errors(purity(pre),q),
                    ns50=measurements(rho[10]),ns150=measurements(rho[30]),
                    max_site3=float(abs(rho[:,2,:2]).max()))
    widths = sorted({int(k[0]) for k in states})
    actual, drift, ref, parity = {},{}, {}, {}
    for mhz in sorted({k[2] for k in states}):
        standards = [driven(j,float(mhz),TIMES) for j in range(8)]
        ref[mhz] = {str(j):score(s) for j,s in enumerate(standards)}
        ref[mhz]["eight_phase_mean"] = score(np.mean(standards,axis=0))
        for n in widths:
            key = f"{n}/{mhz}"
            def at(label,dt="5",w=n):
                return states[str(w),str(label),mhz,dt]
            fixed = at("fixed")
            if abs(fixed[:,2,:2]).max()>1e-11:
                raise ValueError("Parity broken on fixed-total input")
            actual[key] = {str(j):score(at(j)) for j in ["fixed",*range(8)]}
            # Opposite phases preserve populations and flip the independently
            # referenced coherences to site 3. Averaging the pair erases them.
            g = np.array([1.,1.,-1.])
            parity[key] = max(float(abs(at(j+4)-at(j)*g[:,None]*g[None,:]).max())
                              for j in range(4))
            if parity[key] > 1e-9:
                raise ValueError("Phase flip symmetry broken")
            for j in ["fixed",*range(8)]:
                drift[key+"/"+str(j)] = dict(
                    half_step=float(abs(at(j)-at(j,"2.5")).max()),
                    to_largest=float(abs(at(j)-at(j,w=widths[-1])).max()))
    return dict(scores=actual,reference=ref,checks=drift,flip=parity,largest=widths[-1])


if __name__ == "__main__":
    main(run,reduce)
