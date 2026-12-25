"""Track the departing blank past the first return, with all contacts present."""
from math import cos, sin, sqrt, pi
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp, quad
from simulator import observer_register as law
from ..reflector.batch import run, tests
from . import decision, phase, drift, motion

HERE = Path(__file__).parent
FILES = motion.FILES+[HERE/f for f in ("return-protocol.md","return-push.json","test_revisit.py",
                        "observer-motion.json","observer-drift.json","motion.py","drift.py")]
PARTS = {f"{label}-{n}":(n,label) for label in ("near","far","high","low","detuned","aligned")
         for n in (range(19) if label in ("near","far") else
                   (0,1,17) if label=="detuned" else (0,1,9,10,17) if label=="aligned"
                   else (0,3,9,15,17))}


def continuation(theta):
    alpha = pi/45
    g = pi*cos(theta-alpha)
    e = np.array([1.,0.],complex)
    if g<1.:
        return dict(mode=e,action=1.,arrival=None,potential=0.)
    angle = quad(lambda v: sin(v)**2/(g*sqrt(g-sin(v)**2)),0.,pi/2,epsabs=1.e-13)[0]
    z = cos(angle)*np.array([cos(theta),sin(theta)])-1j*sin(angle)*np.array([cos(alpha),sin(alpha)])
    potential = -pi*sin(angle)*cos(alpha)
    ratio = potential*11/5
    turn = 2*quad(lambda v: cos(v)**2/sqrt(1-ratio*cos(v)**2),0.,pi/2,epsabs=1.e-13)[0]
    return dict(mode=cos(turn)*e-sin(turn)*z,action=1-sin(2*turn)*cos(angle)*cos(theta),
                arrival=6.5+motion.flight(g)["duration"],potential=potential,
                first_angle=angle,second_angle=turn)


def independent(theta,t,centre,label,cuts):
    """Solve Newton and oscillator equations simultaneously from just before reset.

    All writers are departing by this cut. Modes remain complex in this solve.
    The preceding rotation is evaluated by the exact contact integral.
    """
    delta = .01 if label=="detuned" else 0.
    z = np.zeros(12,complex)
    z[:6] = 0.,-2.,2*centre+2.,0.,1.,-1.
    z[6:10] = cos(theta),sin(theta),-1.,0.
    coeff = -np.exp(-1j*delta*(t-2)) if label in ("detuned","aligned") else 1j
    z[10:] = coeff*np.array([cos(pi/45),sin(pi/45)])

    def rhs(clock,y):
        out = np.zeros_like(y)
        out[:3] = y[3:6]
        out[0] /= 10.
        out[10:] = -1j*delta*y[10:]
        for j in (0,1):
            r = (y[j+1]-y[j]).real
            if abs(r)>=1:
                continue
            a = slice(6+2*j,8+2*j)
            b = slice(8+2*j,10+2*j)
            force = pi*pi/2*sin(pi*r)*np.vdot(y[a],y[b]).imag
            out[3+j] -= force
            out[4+j] += force
            rate = pi/2*cos(pi*r/2)**2
            out[a] -= rate*y[b]
            out[b] += rate*y[a]
        return out

    times = centre+1.5+np.array(cuts)
    sol = solve_ivp(rhs,(0.,times[-1]),z,t_eval=times,method="DOP853",
                    atol=2.e-14,rtol=2.e-12,max_step=.06)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol.y.T


@law.njit
def follow(x,p,m,z,links,w,ref,size,delta,cuts,e0,p0):
    dt = 1./size
    rot = complex(cos(delta*dt/2),-sin(delta*dt/2))
    snapshots = np.zeros((len(cuts),12),dtype=np.complex128)
    pos = 0
    de,dp,db,dr = 0.,0.,0.,0.
    monitors = np.zeros((len(cuts),2))
    returned = -1.
    for step in range(1,cuts[-1]+1):
        for i in range(2):
            z[ref,i] *= rot
        law.advance(x,p,m,z,links,dt)
        for i in range(2):
            z[ref,i] *= rot
        norm = abs(z[ref,0])**2+abs(z[ref,1])**2
        e = law.energy(x,p,m,z,links)+delta*norm
        de = max(de,abs(e-e0)/e0)
        dp = max(dp,abs(np.sum(p)-p0))
        db = max(db,abs(abs(z[w,0])**2+abs(z[w,1])**2-1.))
        dr = max(dr,abs(norm-1.))
        if returned<0. and abs(x[w]-x[0])<1.:
            returned = step*dt
        if step==cuts[pos]:
            for j in range(3):
                i = 0 if j==0 else (w if j==1 else ref)
                snapshots[pos,j] = x[i]
                snapshots[pos,j+3] = p[i]
                snapshots[pos,6+2*j:8+2*j] = z[i,:2]
            monitors[pos,0] = db
            monitors[pos,1] = dr
            pos += 1
    return snapshots,monitors,de,dp,returned


def solve(n,label,size,other):
    state,events,ref,start = phase.prepare([n],4,label,16 if label=="far" else 0)
    x,p,m,z,links = state
    t,w,action = events[0]
    theta = pi*action/9
    centre = (start-t)/2
    delta = .01 if label=="detuned" else 0.
    orthogonal = label not in ("aligned","detuned")
    if orthogonal:
        z[ref] *= -1j
    _,energy,p0,de,dp = decision.evolve(*state,np.array([t+2]),size,False)
    z[ref] *= np.exp(-1j*delta*(t+2))
    cuts = [4,8,16,32] if label=="far" else [4,8,16]
    offset = centre-2.5
    if other is None:
        other = independent(theta,t,centre,label,cuts)
    history,mon,de2,dp2,returned = follow(*state,w,ref,size,delta,
                                 np.array([(offset+c)*size for c in cuts],dtype=np.int64),energy+delta,p0)
    first = None if returned<0 else returned-offset
    records = {}
    for c,y,(db,dr) in zip(cuts,history,mon,strict=True):
        records[str(c)] = dict(x=y[:3].real.tolist(),p=y[3:6].real.tolist(),
                               modes=decision.amplitudes(y[6:]),
                               actions=[float(np.vdot(a,a).real) for a in y[6:].reshape(3,2)],
                               blank_excursion=db,ref_excursion=dr)
    final = history[-1]
    result = dict(size=size,records=records,energy_error=max(de*energy/(energy+delta),de2),
                  momentum_error=max(dp,dp2),arrival=first,
                  independent=float(np.max(abs(history-other))),
                  final_motion=float(np.max(abs(final[:6]-other[-1,:6]))))
    if orthogonal:
        expected = continuation(theta)
        v = expected.pop("mode")
        if expected["arrival"] is not None:
            expected["arrival"] += centre-8.
        result.update(expected=expected,body_error=float(max(max(abs(final[6:8]-v)),
                      abs(records[str(cuts[-1])]["actions"][0]-expected["action"]))),
                      position_error=abs(history[0,2].real-centre-motion.flight(pi*cos(theta-pi/45))["x"]
                                         +4*motion.flight(pi*cos(theta-pi/45))["p"]),
                      reset_error=float(max(abs(history[0,6:8]-[1,0]))))
    return result,other


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_revisit")
    n,label = PARTS[part]
    data,checks = [],[]
    other = None
    for size in (512,1024,2048,4096):
        result,other = solve(n,label,size,other)
        data.append(result)
        if len(data)<2:
            continue
        flags = []
        last = data[-2:]
        limits = dict(energy_error=1.e-5,momentum_error=1.e-8,independent=1.e-4)
        if "expected" in result:
            limits.update(body_error=1.e-4,reset_error=1.e-8,position_error=1.e-4)
            gate = "8" if label=="far" else "4"
            if max(z["records"][gate]["blank_excursion"] for z in last)>=1.e-8:
                flags.append("early action")
            for z in last:
                a,b = z["arrival"],z["expected"]["arrival"]
                if (a is None)!=(b is None) or (a is not None and abs(a-b)>2./z["size"]):
                    flags.append("return timing")
        for key,tol in limits.items():
            if not max(z[key] for z in last)<tol:
                flags.append(key)
        checks.append(dict(size=size,flags=flags))
        if not flags:
            break
    return dict(data=data,checks=checks,flags=checks[-1]["flags"])


def review(rows):
    by_n = []
    for n in range(19):
        a,b = (rows[f"{loc}-{n}"]["data"][-1] for loc in ("near","far"))
        early,late = a["records"]["4"],a["records"]["16"]
        by_n.append(dict(n=n,arrival=a["arrival"],early=early["x"][2]-8.,
                         old_monitor=a["records"]["8"]["blank_excursion"],
                         delayed_monitor=b["records"]["8"]["blank_excursion"],
                         final=late["actions"][0],body_x=late["x"][0],
                         delayed_final=b["records"]["32"]["actions"][0],
                         reference_change=late["ref_excursion"]))
    cases = [rows[name]["data"][-1] for name in PARTS]
    worst = {k:max(z[k] for z in cases if k in z) for k in
             ("independent","energy_error","momentum_error","body_error","position_error","size")}
    flags = []
    if [v["n"] for v in by_n if v["arrival"] is not None]!=[0,1,2,3,15,16,17,18]:
        flags.append("returns")
    if max(abs(x["delayed_final"]-x["final"]) for x in by_n)>=1.e-4:
        flags.append("delayed response")
    return dict(nominal=by_n,maxima=worst,
                first_failures={k:rows[k]["checks"][0]["flags"] for k in PARTS if rows[k]["checks"][0]["flags"]},
                flags=flags)


if __name__=="__main__":
    run("observer-revisit",(*PARTS,"tests"),FILES,evaluate,review)
