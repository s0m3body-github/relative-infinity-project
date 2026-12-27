"""Check every group of co-moving observers against all spin amplitudes."""
import json
from pathlib import Path
import numpy as np
from . import joint as j, meter as m, meter_study as parent
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-together"
FILES = [*parent.FILES,parent.__file__,D/"joint.py",D/"test_joint.py",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*(f"{axis}-{mask}" for axis in "XYZ" for mask in range(1,16))]


def simulate(team,axis):
    # A matrix for each branch. The partial trace retains cross-branch phases.
    bodies = sorted(team)
    size = 1<<len(bodies)
    rows = j.graph(team)
    cal = []
    for body in bodies:
        z = m.phase(m.relative([(t,body,b) for t,b in team[body]]),axis)
        cal.append(1j**(-int(round(np.angle(z)/(np.pi/2)))))
    branches = []
    for branch in range(size):
        choice = [l for l in range(len(bodies)) if branch>>l&1]
        touches = [(t,bodies[l],b) for l in choice for t,b in team[bodies[l]]]
        branches.append(np.prod([cal[l] for l in choice])*m.branch(touches))
    array = np.stack(branches)/np.sqrt(size)
    bell = sum(m.spin.propagate(u,m.spin.prepare()) for u in array)
    overlap = m.spin.record(bell)["overlap"]
    error = abs(overlap-.5)
    results,states = [],[]
    first = np.arange(size)
    transform = np.array([[(-1)**((x&y).bit_count()) for x in range(size)]
                          for y in range(size)])/np.sqrt(size)
    for h in (0,1):
        rho = (m.EYE+(-1)**h*m.matrix(0,axis))/32
        # Trace out the spins. An unread copy in the logical basis preserves rho.
        ref = m.matrix(0,axis)
        copied = (rho+ref@rho@ref)/2
        error = max(error,np.linalg.norm(copied-rho))
        state = (array@rho).reshape(size,-1)@array.reshape(size,-1).conj().T
        states.append(state)
        returned = sum(m.spin.propagate(u,rho) for u in array)
        p = j.probabilities(rows,h)
        found = (transform@state@transform.T).diagonal().real
        error = max(error,np.linalg.norm(returned-m.spin.propagate(m.travel(12),rho)),
                    max(abs(found-p)),np.linalg.norm(state@state-state))
        marginals = []
        for l,row in enumerate(rows):
            sign = found[(first>>l&1)==h].sum()
            error = max(error,abs(sign-(.5 if row else 1.)))
            marginals.append(round(float(sign),10))
        select = 1-2*(first&1)
        damaged = state*(1+np.outer(select,select))/2
        lost = (transform@damaged@transform.T).diagonal().real
        error = max(error,abs(lost[(first&1)==h].sum()-.5))
        results.append(p)
    error = max(error,abs(np.trace(states[0]@states[1])))
    distance = sum(abs(a-b) for a,b in zip(*results))/2
    return dict(graph=rows,local=marginals,readout=results,parity_tv=distance,
                bell=overlap,error=float(error))


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_joint")
    axis,mask = part.split("-")
    bodies = [i for i in range(4) if int(mask)>>i&1]
    ref = json.loads((D/"access.json").read_bytes())["audit"]["access"]
    solo = {i:ref[str(i)][axis]["general"] for i in bodies}
    choice = j.choose(bodies,axis)
    trial = simulate(solo,axis)
    flags = []
    result = dict(flags=flags,first=trial,plan=choice)
    if choice["deadline"] is not None:
        team = choice["team"]
        shared = simulate(team,axis)
        if any(shared["graph"]) or shared["error"]>1e-10:
            flags.append("shared")
        result["shared"] = shared
        for i in bodies:
            if len(bodies)>1 and any(j.graph({b:p for b,p in team.items() if b!=i})):
                flags.append("withdrawal")
    if trial["error"]>1e-10:
        flags.append("independent")
    return result


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    report = {}
    worst = 0.
    for axis in "XYZ":
        cells = [rows[f"{axis}-{i}"] for i in range(1,16)]
        deadline = [z["plan"]["deadline"] for z in cells]
        for i,z in enumerate(cells,1):
            worst = max(worst,z["first"]["error"],z.get("shared",{}).get("error",0))
            if deadline[i-1] and any((deadline[k-1] or 11)>deadline[i-1]
                                      for k in range(1,i) if k&i==k):
                flags.append([axis,i])
        report[axis] = dict(deadlines=deadline,first=cells[-1]["first"],plan=cells[-1]["plan"])
    return dict(flags=flags,tests=rows["tests"]["tests"],worst=worst,groups=report)


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
