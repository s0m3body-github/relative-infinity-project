"""Two receivers in one world. Only the scoring functions know a case label."""
from math import cos, sin, sqrt, fsum, pi
from pathlib import Path
import numpy as np
from numba import njit
from scipy.integrate import solve_ivp
from ..reflector.batch import run, tests
from . import isolated_world as world, isolation_ode, writer

HERE = Path(__file__).parent
FILES = writer.FILES+[HERE/f for f in ("tandem.py","writer.py","test_tandem.py",
                                        "isolated_world.py","isolation_ode.py")]
CASES = dict(empty=(0,1),full=(108,1),low=(108,107/108),drift=(108,1),
             unseen=(108,1),disconnect=(108,107/108),miss=(17,1),nine=(9,1),turn=(18,1),
             pre=(35,1),post=(36,1),half=(36,.5),quarter=(72,.25),eighth=(9,.125),
             fine=(5,1/16),start=(1,sqrt(.5)),left=(25,sqrt(.5)),right=(26,sqrt(.5)),
             later=(51,sqrt(.5)),repeat=(77,sqrt(.5)))
CASES.update({"zero-action":(24,0),"full-late":(108,1),"low-late":(108,107/108),
              "low-energy":(108,107/108)})
PARTS = ["tests"]+[f"{mode}-{c}" for c in CASES for mode in ("flow","ode")]
V = sqrt(8/3)*sin(pi/6*215/216)
LATE = 200
W = 14


def strengths(case):
    n,w = CASES[case]
    return [1.]+[106/107]*107 if case=="drift" else [w]*n


def prepare(case):
    """Fixed contact graph. No deletion, blank replacement or injection while running."""
    actions = strengths(case)
    n = len(actions)
    last = 20+4*n+(32 if case.endswith("-late") else 0)
    x,p = [],[]
    m = np.ones(n+W)
    z = np.zeros((n+W,4),complex)
    links = []
    for j,X in ((0,0),(6,LATE)):
        export = last+12+X
        read = export+56
        x.extend([X,X-export,X+12,X+13+read/3,X+13-read/3,X+22])
        p.extend([0.,1.,0.,-1/3,1/3,0.])
        m[j] = 10
        z[j,0],z[j+1,0] = 1.,-1.
        z[j+2,:2] = (-sqrt(255)+1j)/16*np.array([cos(pi/45),sin(pi/45)])
        z[j+3,3] = sqrt(2)
        for kind,i,k,lane in ((4,1,0,0),(4,2,1,0),(4,2,3,2),(4,4,2,2),(3,4,5,2)):
            links.append((kind,i+j,k+j,lane))
    # Sample the first writer at t=8. After it leaves, the moving mass
    # reaches the probe. Its kinetic energy pays for any subsequent motion.
    x.extend([-16.,-16.-24*V])
    p.extend([0.,V])
    z[12,0] = 1
    links.append((3,12,13,0))
    if n and case!="unseen":
        links.append((1,12,W,0))
    for j,w in enumerate(actions,W):
        x.append(-24.-4*(j-W))
        p.append(1.)
        z[j,:2] = (sqrt(w),0) if case=="low-energy" else (sqrt((1+w)/2),sqrt((1-w)/2))
        if case!="disconnect":
            links.append((0,j,0,0))
        links.append((0,j,6,0))
    cuts = [12]+[last+X+dt for X in (0,LATE) for dt in (6,16,40,76,164)]
    state = (np.array(x),np.array(p),m,z,np.array(links,dtype=np.int64))
    return state,np.array(cuts,dtype=np.int64)


@njit
def equations(t,state,mass,common,calibration):
    """Independent simultaneous solver. The previous ODE omits the C reader."""
    f = isolation_ode.rhs(t,state,mass,common).reshape((len(mass),6))
    y = state.reshape((len(mass),6))
    for row in range(len(calibration)):
        _,i,j,_ = calibration[row]
        r = (y[i,0]-y[j,0]).real
        if abs(r)<1.:
            spin = 2*(np.conj(y[i,2])*y[i,3]).imag
            c = abs(y[j,2])**2-abs(y[j,3])**2
            g = pi*(1+cos(pi*r))/12
            f[i,2] -= g*c*y[i,3]
            f[i,3] += g*c*y[i,2]
            f[j,2] -= 1j*g*spin*y[j,2]
            f[j,3] += 1j*g*spin*y[j,3]
            impulse = pi*pi/12*sin(pi*r)*c*spin
            f[i,1] += impulse
            f[j,1] -= impulse
    return f.ravel()


def direct(state,times):
    x,p,m,z,e = state
    y0 = np.column_stack((x,p,z)).ravel()
    result = solve_ivp(equations,(0.,float(times[-1])),y0,t_eval=times,
                       args=(m,e[e[:,0]!=1],e[e[:,0]==1]),method="DOP853",
                       rtol=2.e-12,atol=2.e-14,max_step=.08)
    if not result.success:
        raise ArithmeticError(result.message)
    return result.y.T.reshape((len(times),len(m),6))


def budget(y,m,e):
    x,p,z = y[:,0].real,y[:,1].real,y[:,2:]
    energy,action = world.totals(x,p,m,z,e)
    return np.array([energy,np.sum(p),action])


def score(case,size,state,cuts,y,errors):
    n,w = CASES[case]
    x,p,m,z,edges = state
    actions = strengths(case)
    initial = budget(np.column_stack((x,p,z)),m,edges)
    deltas = np.array([budget(f,m,edges)-initial for f in y])
    residual = np.maximum(errors,np.max(abs(deltas),axis=0))
    flags = [k for k,u,a in zip(("energy","momentum","action"),residual,(2.e-5,1.e-8,1.e-8)) if u>=a]
    def check(error,tol,label):
        if not error<tol:
            flags.append(label)
    writer_error = 0.
    if n:
        writer_error = float(max(np.max(abs(y[-1,W:,2:]-z[W:])),
                                 np.max(abs(y[-1,W:,1]-1)),np.max(abs(y[-1,W:,0]-x[W:]-cuts[-1]))))
    check(writer_error,1.e-6,"writer disturbance")
    probe = float(abs(y[0,12,3])**2)
    velocity = float(y[-1,12,1].real)
    first = actions[0] if n and case!="unseen" else 0.
    check(abs(probe-sin(pi*first/6)**2),1.e-6,"first population")
    check(abs(velocity-(V if first>215/216 else 0.)),1.e-5,"probe")
    records = []
    for j,X,base in ((0,0,1),(6,LATE,6)):
        total = 0. if j==0 and case=="disconnect" else fsum(actions)
        angle = pi*total/9
        expected = [cos(angle),sin(angle)]
        action,d = writer.calculation(1,total)
        written,export,silent,read,end = y[base:base+5]
        memory = max(np.max(abs(written[j,2:4]-expected)),np.max(abs(export[j+1,2:4]-expected)),
                     np.max(abs(y[base+1:,j,2:4]-[1,0])))
        position = float(silent[j+2,0].real-X-12)
        drift = float(np.max(abs(y[base+2:,j+2,0]-X-12-d)))
        observed = float(abs(read[j+4,5])**2)
        speed = float(end[j+5,1].real)
        separating = (end[j+5,1]-end[j+4,1])*(end[j+5,0]-end[j+4,0])
        check(memory,1.e-6,"memory")
        check(drift,1.e-5,"position")
        check(abs(observed-action),1.e-5,"collector")
        check(max(abs(speed-(1/3 if action>1/24 else 0.)),abs(y[-1,j+5,1]-speed)),1.e-5,"speed")
        if separating.real<=0 or abs(end[j+5,0]-end[j+4,0])<=1:
            flags.append("unfinished")
        records.append(dict(written=written[j,2:4].real.tolist(),memory_error=float(memory),
                            position=position,position_error=drift,collector=observed,
                            target=speed,decision=int(speed>.25),time=int(cuts[base+4])))
    if (records[0]["decision"]!=records[1]["decision"])!=(case=="disconnect"):
        flags.append("comparison")
    return dict(resolution=size,initial=initial.tolist(),residual=residual.tolist(),
                endpoint=deltas[-1].tolist(),writer_error=writer_error,records=records,
                probe=probe,probe_speed=velocity,flags=flags)


def vector(level):
    return np.array([level["probe_speed"],*(r[k] for r in level["records"]
                     for k in ("position","collector","target"))])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_tandem")
    method,case = part.split("-",1)
    state,times = prepare(case)
    levels = []
    if method=="ode":
        levels.append(score(case,"DOP853",state,times,direct(state,times),np.zeros(3)))
    else:
        for size in (128,512,1024,2048,4096,8192):
            out,_,errors,_ = world.integrate(*(x.copy() for x in state),times,size)
            current = score(case,size,state,times,out,errors)
            if levels:
                change = float(np.max(abs(vector(current)-vector(levels[-1]))))
                current["change"] = change
                if change>=1.e-5:
                    current["flags"].append("refinement")
            levels.append(current)
            if len(levels)>=2 and not current["flags"]:
                break
    return dict(times=times.tolist(),bodies=len(state[0]),links=len(state[-1]),levels=levels,
                flags=levels[-1]["flags"])


def review(rows):
    cases = {}
    flags = []
    for case in CASES:
        levels = rows["flow-"+case]["levels"]
        last = levels[-1]
        other = rows["ode-"+case]["levels"][0]
        difference = float(np.max(abs(vector(last)-vector(other))))
        if difference>=1.e-5 or last["flags"] or other["flags"]:
            flags.append(case)
        cases[case] = dict(speed=[v["target"] for v in other["records"]],
                           sampled=other["probe_speed"],steps=last["resolution"],
                           rejected=sum(bool(z["flags"]) for z in levels[:-1]),difference=difference)
    return dict(cases=cases,rejected=sum(r["rejected"] for r in cases.values()),
                max_difference=max(r["difference"] for r in cases.values()),
                max_flow=np.max([rows["flow-"+c]["levels"][-1]["residual"] for c in CASES],axis=0).tolist(),
                max_ode_at_cuts=np.max([rows["ode-"+c]["levels"][0]["residual"] for c in CASES],axis=0).tolist(),
                flags=flags)


if __name__=="__main__":
    run("observer-tandem",PARTS,FILES,evaluate,review)
