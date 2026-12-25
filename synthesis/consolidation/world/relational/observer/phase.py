"""An exported state meets a coherent reference. No new interaction kernel."""
from math import ceil, cos, pi, radians, sin, sqrt
from pathlib import Path
import numpy as np
from simulator import observer_register as law
from simulator.observation import ReaderMemory, World, project
from ..reflector.batch import run, tests
from . import decision

HERE = Path(__file__).parent
FILES = [HERE/name for name in ("decision.py","register-protocol.md","phase-protocol.md",
                                 "phase-push.json","test_phase.py")]
FILES += ["simulator/observer_register.py","simulator/observation.py"]
SINGLE = {f"a{a}-n{n}":(a,n) for a in (0,4,5) for n in range(19)}
REPEATED = {f"reuse-{a}-{n}":(a,n) for a in (0,4) for n in range(18)}
SIZES = (128,256)


def read(memory):
    """External meter receives only the two local modes of the recipient."""
    if type(memory) is not ReaderMemory:
        raise TypeError("expected local modes")
    return sum(abs(z)**2 for z in memory.first_pair)


def prepare(counts,angle,mode="nominal",wait=0):
    rng = np.random.default_rng(31927)
    gains = np.random.default_rng(8301)
    x,p,m,z,links = [0.],[0.],[10.],[[1.,0.,0.,0.]],[]

    def carrier(start,velocity,pair):
        x.append(float(start))
        p.append(float(velocity))
        m.append(1.)
        z.append([*pair,0.,0.])
        return len(x)-1

    last = 0
    events = []
    for n in counts:
        # Eight-slot equal-action control uses partial polarization at unit norm.
        length = 8 if mode=="weighted" else 18
        times = last+np.cumsum(rng.uniform(4.,7.,length))
        active = set(rng.permutation(length)[:n])
        action = 0.
        for slot,t in enumerate(times):
            gain = 1.
            c = 0.
            if slot in active:
                if mode=="weighted":
                    c = 2./n
                else:
                    c = 1.
                    gain = {"low":.99,"high":1.01}.get(mode,1.)
                    if mode=="random":
                        gain += gains.uniform(-.01,.01)
            action += gain*c
            i = carrier(-t,1.,(sqrt(gain*(1+c)/2),sqrt(gain*(1-c)/2)))
            links.append((0,i,0))
        last = ceil(times[-1])+6
        blank = carrier(-last,1.,(-1.,0.))
        links.append((4,blank,0))
        events.append((last,blank,action))

    sign = 1 if mode=="reverse" else -1
    alpha = radians(angle)
    start = last+16+2*wait
    ref = carrier(start,-1.,(sign*cos(alpha),sign*sin(alpha)))
    if mode!="off":
        links.extend((4,ref,blank) for _,blank,_ in events)
    z = np.asarray(z,complex)
    if mode=="common":
        z *= np.exp(.37j)
    state = (np.array(x),np.array(p),np.array(m),z,np.array(links,dtype=np.int64))
    return state,events,ref,start


def solve(counts,angle,size,mode="nominal",wait=0):
    state,events,ref,start = prepare(counts,angle,mode,wait)
    x,p,m,z,links = state
    phasor = z[0,0]
    b = z[ref,:2].copy()
    cuts = [(t-2,t+2,ceil((t+start)/2)+2) for t,_,_ in events]
    times = np.array(sorted({t for triplet in cuts for t in triplet}),dtype=np.int64)
    history,e0,p0,de,dp = decision.evolve(*state,times,size,False)
    frames = dict(zip(times,history,strict=True))
    shots = []
    worst = 0.
    for (t,w,action),(before,after,out) in zip(events,cuts,strict=True):
        memory = frames[before][0,2:4]
        reset = frames[after][0,2:4]
        export = frames[after][w,2:4]
        final = frames[out]
        blank,reference = final[w,2:4],final[ref,2:4]
        post = World.from_arrays(final[:,0].real,final[:,1].real,m,final[:,2:],links)
        energy = read(project(post,ref))
        # This computation uses the prepared action only in the independent score.
        theta = action*pi/9
        a = phasor*np.array([cos(theta),sin(theta)])
        if mode=="off":
            other = a
        else:
            other,b = (a-b)/sqrt(2),(a+b)/sqrt(2)
        expected = float(np.vdot(b,b).real)
        diffs = [abs(energy-expected),abs(final[w,1]-1),abs(final[ref,1]+1),
                 max(abs(memory-a)),max(abs(export-a)),max(abs(blank-other)),
                 max(abs(reference-b)),max(abs(reset-[phasor,0.])),
                 abs(frames[after][0,0]),abs(frames[after][0,1])]
        worst = max(worst,float(max(diffs)))
        shots.append(dict(energy=energy,expected=expected,action=action,cut=out,
                          stored=decision.amplitudes(memory),reset=decision.amplitudes(reset),
                          exported=decision.amplitudes(export),quadratic=list(law.stokes(*memory)),
                          blank=decision.amplitudes(blank),recipient=decision.amplitudes(reference),
                          other_energy=float(np.vdot(blank,blank).real),
                          momenta=[float(final[i,1].real) for i in (w,ref)]))
    return dict(shots=shots,energy=e0,momentum=p0,energy_error=de,momentum_error=dp,
                ideal_error=worst)


def compare(counts,alpha,mode="nominal",wait=0):
    a,b = (solve(counts,alpha,size,mode,wait) for size in SIZES)
    change = max(abs(x["energy"]-y["energy"]) for x,y in zip(a["shots"],b["shots"],strict=True))
    maximum = {k:max(a[k],b[k]) for k in ("energy_error","momentum_error","ideal_error")}
    maximum["change"] = change
    return dict(maxima=maximum,coarse=[x["energy"] for x in a["shots"]],fine=b)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_phase")
    if part in SINGLE:
        angle,n = SINGLE[part]
        modes = ["nominal","low","high","random"]
        if angle==4:
            modes += ["reverse","off","common","wait"]
        rows = {name:compare([n],angle,name,1024 if name=="wait" else 0) for name in modes}
    elif part in REPEATED:
        angle,n = REPEATED[part]
        rows = {str(first):compare([first,n,9],angle) for first in (0,9)}
    else:
        rows = {str(n):compare([n],4,"weighted") for n in (2,7)}
    limits = dict(energy_error=1.e-5,momentum_error=1.e-8,ideal_error=1.e-8,change=1.e-4)
    flags = [[key,k] for key,row in rows.items() for k,tol in limits.items()
             if not row["maxima"][k]<tol]
    return dict(data=rows,flags=flags)


def review(rows):
    flags = []
    def shot(a,n,case="nominal"):
        return rows[f"a{a}-n{n}"]["data"][case]["fine"]["shots"][0]
    def energy(a,n,case="nominal"):
        return shot(a,n,case)["energy"]
    signs,quadratic,mixture = [],[],[]
    for n in range(10):
        a,b = shot(4,n),shot(4,n+9)
        signs.append(float(np.max(abs(np.array(a["stored"])+b["stored"]))))
        quadratic.append(float(np.max(abs(np.subtract(a["quadratic"],b["quadratic"])))))
        # Each law assigns weight 1/2 to each atom. Compare by pairing reversals.
        for i,j in [(n,n+9),(n+9,n)]:
            mixture.append(abs(energy(4,i,"reverse")-energy(4,j)))
    rng = np.random.default_rng(7719)
    # Blind evaluation under the nominal orientation. No sampled orientation tag
    # reaches the decoder, which just compares the two expected energies.
    fair = []
    for n in range(9):
        labels = rng.integers(0,2,4096)
        hidden = rng.integers(0,2,4096)
        values = np.array([[energy(4,i,mode) for mode in ("nominal","reverse")] for i in (n,n+9)])
        sample = values[labels,hidden]
        answer = abs(sample-values[1,0])<abs(sample-values[0,0])
        fair.append(float(np.mean(answer==labels)))
    controls = dict(sign=max(signs),quadratic=max(quadratic),paired_mixture=max(mixture),
                    no_contact=max(abs(energy(4,n,"off")-1.) for n in range(19)),
                    common=max(abs(energy(4,n,"common")-energy(4,n)) for n in range(19)),
                    wait=max(abs(energy(4,n,"wait")-energy(4,n)) for n in range(19)),
                    cycle=abs(energy(4,0)-energy(4,18)))
    values = [energy(0,n) for n in (0,9,18)]
    equal = [rows["weighted"]["data"][str(n)]["fine"]["shots"][0] for n in (2,7)]
    controls["weighted"] = abs(equal[0]["energy"]-equal[1]["energy"])
    if max(controls.values())>=1.e-8:
        flags.append("relative sign or controls")
    reuse = {}
    for angle in (0,4):
        for first in (0,9):
            def shots(n):
                return rows[f"reuse-{angle}-{n}"]["data"][str(first)]["fine"]["shots"]
            seconds = [shots(n)[1]["energy"] for n in range(18)]
            reuse[f"{angle}-{first}"] = dict(first=shots(0)[0]["energy"],second=seconds,
                third=[shots(n)[2]["energy"] for n in range(18)],
                conflicts=[[i,j] for i in range(18) for j in range(i)
                           if abs(seconds[i]-seconds[j])<=.02])
    if max(abs(x-.5) for x in reuse["0-0"]["second"])>=1.e-8:
        flags.append("depleted")
    all_data = [r["maxima"] for p,v in rows.items() if p!="tests" for r in v["data"].values()]
    maxima = {k:max(a[k] for a in all_data) for k in all_data[0]}
    return dict(controls=controls,energy_0_9_18=values,fair_accuracies=fair,reuse=reuse,
                maxima=maxima,flags=flags)


if __name__=="__main__":
    run("observer-phase",(*SINGLE,*REPEATED,"weighted","tests"),FILES,evaluate,review)
