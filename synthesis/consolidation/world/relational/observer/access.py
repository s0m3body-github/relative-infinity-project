"""Check causal isolation and partial information on a real register history."""
from dataclasses import asdict
import json
from pathlib import Path
from struct import pack

from simulator.observation import World, infer, obj, obs, project
from ..reflector.batch import run, tests
from . import decision

HERE = Path(__file__).parent
FILES = [HERE/name for name in ("decision.py", "observer-decision.json", "access-protocol.md",
                                 "access-push.json", "test_wave.py", "wave.py")]
FILES += ["simulator/"+name+".py" for name in ("observation","observer_register","test_observation")]
SIZES = (128,256)
CASES = {f"{kind}-{size}": (kind,size) for kind in
         (*map(str, range(9)),"reset","alias","disconnect") for size in SIZES}


def values(body):
    return (body.x,body.p,body.mass,*(v for a in body.modes for v in (a.real,a.imag)))


def bits(world,indices):
    return b"".join(pack("!11d",*values(world.bodies[i])) for i in indices)


def distance(a,b,indices):
    return max(abs(x-y) for i in indices for x,y in
               zip(values(a.bodies[i]),values(b.bodies[i]),strict=True))


def assembly(n,kind="matched",change=""):
    state,cuts,spec = decision.prepare(kind,n)
    x,p,m,z,links = state
    first = spec["readers"][0][0]
    if change=="hidden":
        for i in range(1,first):
            if z[i,1]==0.:
                z[i,0] *= -1
            else:
                z[i,1] *= -1
    elif change=="disconnect":
        links = [edge for edge in links if not (edge[1]==first and edge[0] in (1,2))]
    return World.from_arrays(x,p,m,z,links),cuts,spec


def inspect(preparation,size):
    current,cuts,spec = preparation
    before = 0
    history = {}
    for cut,end in zip(decision.CUTS,cuts,strict=True):
        current = obj(current,int(end-before)*size,1./size)
        history[cut] = current
        before = end
    rounds = []
    for (r,t),cut in zip(spec["readers"],("read","final"),strict=True):
        state = history[cut]
        memory = project(state,r)
        record = obs(memory)
        target = state.bodies[t]
        rounds.append(dict(record=asdict(record),single=infer(obs(memory,second=False)),
                           both=infer(record),speed=target.p/target.mass))
    return history,rounds


def hidden(n,size):
    prep = assembly(n)
    world,cuts,spec = prep
    a,rounds = inspect(prep,size)
    b,other = inspect(assembly(n,change="hidden"),size)
    writers = range(1,spec["readers"][0][0])
    common = [i for i in range(len(world.bodies)) if i not in writers]
    equal = {cut:bits(a[cut],common)==bits(b[cut],common) for cut in decision.CUTS[1:]}
    all_ids = range(len(world.bodies))
    direct = obj(world,int(cuts[-1])*size,1./size)
    same_final = bits(direct,all_ids)==bits(a["final"],all_ids)
    quiet = a["quiet"]
    retreat = min(quiet.bodies[i].x-quiet.bodies[0].x for i in writers)
    changed = [i for i in writers if a["quiet"].bodies[i]!=b["quiet"].bodies[i]]
    # These receding writers couple only to the body, which stays at rest.
    isolated = (retreat>1 and all(quiet.bodies[i].p>0 for i in writers)
                and all(a[k].bodies[0].p==0 for k in a))
    old = json.loads((HERE/"observer-decision.json").read_bytes())["results"][f"matched-{n}"]
    baseline = old["fine" if size==256 else "coarse"]["rounds"]
    deviation = max(abs(x-y) for r,z in zip(rounds,baseline,strict=True)
                    for x,y in zip((*r["record"].values(),r["speed"]),
                                   (*z["channels"],z["target_v"]),strict=True))
    checks = dict(complete_state=all(equal.values()),retreat=isolated,
                  histories=len(changed)==len(writers),direct=same_final,
                  populations=rounds==other and rounds[0]["both"]==(n,),
                  archive=deviation<1.e-10)
    return dict(equal=equal,uninspected=same_final,nearest=retreat,changed=changed,
                archive_difference=deviation,rounds=rounds,flags=[k for k,v in checks.items() if not v])


def reset(size):
    prep = assembly(0)
    a,ra = inspect(prep,size)
    b,rb = inspect(assembly(4),size)
    blank = prep[2]["blank"]
    ids = [0,*range(blank+1,len(prep[0].bodies))]
    diffs = {k:distance(a[k],b[k],ids) for k in ("rearmed","second","final")}
    export = distance(a["rearmed"],b["rearmed"],[blank])
    return dict(differences=diffs,exported=export,rounds=[ra,rb],
                flags=[] if max(diffs.values())<1.e-8 and export>.5 else ["reset"])


def alias(size):
    a,ra = inspect(assembly(2,"unblanked"),size)
    b,rb = inspect(assembly(7,"unblanked"),size)
    gap = abs(ra[0]["record"]["first"]-rb[0]["record"]["first"])
    checks = dict(
        first=gap<.02 and ra[0]["single"]==rb[0]["single"]==(2,7),
        states=distance(a["quiet"],b["quiet"],[0])>.1,
        both=[r["both"] for r in ra+rb]==[(2,),(5,),(7,),(1,)],
        action=abs(ra[1]["speed"])<1.e-4 and abs(rb[1]["speed"]-4/3)<1.e-4)
    return dict(rounds=[ra,rb],gap=gap,flags=[k for k,v in checks.items() if not v])


def disconnect(size):
    a,ra = inspect(assembly(4),size)
    b,rb = inspect(assembly(4,change="disconnect"),size)
    disconnected = rb[0]
    checks = dict(initial=a["quiet"].bodies==b["quiet"].bodies,
                  intact=ra[0]["both"]==(4,),incompatible=not disconnected["both"],
                  balanced=max(map(abs,disconnected["record"].values()))<1.e-10)
    return dict(rounds=[ra,rb],flags=[k for k,v in checks.items() if not v])


def evaluate(part):
    if part=="tests":
        return tests("simulator.test_observation",__package__+".test_wave")
    if part.startswith("fourth"):
        n = int(part[-1])
        fresh = decision.solve("matched",n,256,True)
        old = json.loads((HERE/"observer-decision.json").read_bytes())["results"][f"matched-{n}"]["fine"]
        error = max(abs(r[k]-s[k]) if k=="target_v" else
                    max(abs(x-y) for x,y in zip(r[k],s[k],strict=True))
                    for r,s in zip(fresh["rounds"],old["rounds"],strict=True)
                    for k in ("channels","target_v"))
        return dict(rounds=fresh["rounds"],energy=fresh["energy_error"],error=error,
                    flags=[] if error<1.e-4 else ["composition"])
    kind,size = CASES[part]
    if kind.isdecimal():
        return hidden(int(kind),size)
    return {"reset":reset,"alias":alias,"disconnect":disconnect}[kind](size)


def review(rows):
    hidden_rows = [rows[k] for k,(kind,_) in CASES.items() if kind.isdecimal()]
    return dict(exact_pairs=sum(all(r["equal"].values()) for r in hidden_rows),
                no_inspection=sum(r["uninspected"] for r in hidden_rows),
                archive_difference=max(r["archive_difference"] for r in hidden_rows),
                worst_reset=max(max(rows[f"reset-{s}"]["differences"].values()) for s in SIZES),
                fourth_order=max(rows[f"fourth-{n}"]["error"] for n in (0,4)),
                flags=[])


if __name__=="__main__":
    run("observer-access",(*CASES,"tests","fourth-0","fourth-4"),FILES,evaluate,review)
