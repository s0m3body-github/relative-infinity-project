"""An assembly of physical first-writer probes. Only the audit uses gain classes."""
from fractions import Fraction as Q
import json
from math import pi, sin, sqrt
from pathlib import Path
import numpy as np
from simulator.predictive_states import compile_stops
from ..reflector.batch import run, tests
from . import tandem, writer

HERE = Path(__file__).parent
FILES = tandem.FILES+[HERE/f for f in ("writer-code-protocol.md","writer-code-push.json",
    "test_writer_code.py","observer-writer-window.json","observer-writer.json",
    "observer-writer-bounds.json","observer-common-power.json","observer-tandem.json")]
FILES += ["simulator/predictive_states.py","simulator/test_predictive_states.py"]
PARTS = (["tests","table","checks"]+[f"{s}-{i}" for s in ("flow","ode") for i in range(16)]
         +[f"{s}-{i}" for s in ("irr","wave") for i in range(4,14)])
WINDOW = json.loads((HERE/"observer-writer-window.json").read_bytes())
CODES = WINDOW["audit"]["calibration"]
CUTS = [(Q(a),Q(b)) for a,b,n,sign in CODES["108"]["cuts"]]


def gain(i):
    if i==15:
        i = 14
    a = CUTS[i-1][1] if i else Q(99,100)
    b = CUTS[i][0] if i<len(CUTS) else Q(101,100)
    if a>=b:
        raise ArithmeticError("uncertain representative")
    return (a+b)/2


def speeds():
    return [sqrt(8/3)*sin(pi*float((a+b)/2)/6) for a,b in CUTS]


def prepare(i):
    # The first writer, followed in storage order by a probe and a moving mass per cut.
    x,p = [0.],[1.]
    m = np.ones(29)
    z = np.zeros((29,4),complex)
    z[0,0] = sqrt(float(gain(i)))
    edges = []
    cuts = []
    for j,v in enumerate(speeds()):
        k = len(x)
        position = 4*(j+1)
        x.extend([position,position-(position+6)*v])
        p.extend([0.,v])
        z[k,0] = 1.
        if i!=15:
            edges.append((1,k,0,0))
        edges.append((3,k,k+1,0))
        cuts.append(position+2)
    return (np.array(x),np.array(p),m,z,np.array(edges,dtype=np.int64)),np.array(cuts+[160])


def decode(velocities):
    """No label, writing time, mode amplitudes or event list."""
    if len(velocities)!=14:
        raise ValueError("incomplete record")
    bits = [int(x>.4) for x in velocities]
    if bits!=sorted(bits,reverse=True):
        raise ValueError("non-prefix record")
    return sum(bits)


def measure(i,state,y,peak,size):
    x,p,m,z,e = state
    initial = tandem.budget(np.column_stack((x,p,z)),m,e)
    errors = np.maximum(peak,np.max(np.abs([tandem.budget(f,m,e)-initial for f in y]),axis=0))
    flags = [label for label,d,lim in zip(("energy","momentum","action"),errors,(2.e-5,1.e-8,1.e-8))
             if not d<lim]
    v = y[-1,1::2,1].real
    try:
        index = decode(v)
    except ValueError:
        index = -1
    target = i if i!=15 else 0
    wanted = np.array([a if j<target else 0. for j,a in enumerate(speeds())])
    population = np.array([abs(y[j,1+2*j,3])**2 for j in range(14)])
    error = float(np.max(abs(population-(sin(pi*float(gain(i))/6)**2 if i!=15 else 0.))))
    speed_error = float(np.max(abs(v-wanted)))
    writer_error = float(max(abs(y[-1,0,0]-160),abs(y[-1,0,1]-1),max(abs(y[-1,0,2:]-z[0]))))
    quiet = min(abs(y[-1,a,0]-y[-1,b,0]) for _,a,b,_ in e)
    separating = min(((y[-1,a,0]-y[-1,b,0])*(y[-1,a,1]-y[-1,b,1])).real for _,a,b,_ in e)
    for check,name in [(index==target,"receipt"),(speed_error<1.e-5,"velocity"),
                       (quiet>1 and separating>0,"separation"),(error<1.e-6,"population"),
                       (writer_error<1.e-6,"writer")]:
        if not check:
            flags.append(name)
    return dict(level=size,gain=str(gain(i)),initial=initial.tolist(),residual=errors.tolist(),
                receipt=index,velocities=v.tolist(),speed_error=speed_error,clearance=float(quiet),
                population_error=error,writer_error=writer_error,flags=flags)


def comparison(kind,i):
    state,times = prepare(i)
    levels = []
    if kind=="ode":
        levels.append(measure(i,state,tandem.direct(state,times),np.zeros(3),"DOP853"))
    else:
        for size in (128,512,1024,2048,4096,8192):
            y,_,peak,_ = tandem.world.integrate(*(x.copy() for x in state),times,size)
            current = measure(i,state,y,peak,size)
            if levels:
                diff = max(abs(a-b) for a,b in zip(current["velocities"],levels[-1]["velocities"]))
                current["change"] = diff
                if diff>=1.e-5:
                    current["flags"].append("refinement")
            levels.append(current)
            if len(levels)>1 and not current["flags"]:
                break
    return dict(levels=levels,flags=levels[-1]["flags"])


def compilation(words):
    machine = compile_stops(words)
    assert all(machine.sequence(s,len(w))==w for s,w in zip(machine.starts,words,strict=True))
    m,k = len(machine.output),machine.state_bits
    return dict(states=m,bits=k,starts=machine.starts,successor=machine.successor,output=machine.output,
                packed_table_bits=m*(k+1)+k*len(machine.starts))


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_writer_code","simulator.test_predictive_states")
    if part=="table":
        tables = {k:compilation(c["patterns"]) for k,c in CODES.items()}
        return dict(tables=tables,flags=[])
    if part=="checks":
        errors = []
        for name in ("writer","writer-bounds","writer-window","tandem","common-power"):
            doc = json.loads((HERE/f"observer-{name}.json").read_bytes())
            from rip_queue.data import sha
            errors.extend(p for p,d in doc["sources"].items() if sha(Path(p))!=d)
            if doc["flags"]:
                errors.append(name)
        return dict(flags=errors)
    mode,index = part.split("-")
    i = int(index)
    if mode in ("flow","ode"):
        return comparison(mode,i)
    if mode=="irr":
        archive = json.loads((HERE/"observer-writer-bounds.json").read_bytes())
        bits = "".join(archive["results"][f"irr-{x}"]["word"] for x in range(64))
    else:
        bits = "".join(WINDOW["results"][f"clock-{j}"]["word"] for j in range(16))
    word = bits[:2**i+1]
    result = compilation([word])
    reference = writer.minimal(word)
    return dict(states=result["states"],bits=result["bits"],
                flags=[] if result["states"]==reference["states"] else ["state count"])


def review(rows):
    flags = []
    summary = {}
    table = rows["table"]["tables"]["108"]
    counted = 0
    for i in range(16):
        levels = rows[f"flow-{i}"]["levels"]
        a,b = levels[-1],rows[f"ode-{i}"]["levels"][0]
        diff = max(abs(x-y) for x,y in zip(a["velocities"],b["velocities"]))
        if diff>=1.e-5 or a["receipt"]!=b["receipt"]:
            flags.append([i,"solver"])
        index = a["receipt"]
        if not 0<=index<=14:
            flags.append([i,"index"])
            continue
        state = table["starts"][index]
        observed = ""
        for _ in range(109):
            observed += table["output"][state]
            state = table["successor"][state]
        expected = CODES["108"]["patterns"][min(14,i)]
        if (observed==expected)!=(i!=15):
            flags.append([i,"predictions"])
        if i!=15:
            counted += len(expected)
        summary[str(i)] = dict(index=index,difference=diff,level=a["level"],
                               mismatches=[n for n,(x,y) in enumerate(zip(observed,expected)) if x!=y])
    return dict(cases=summary,stops=counted,speeds=speeds(),
                states={h:z["states"] for h,z in rows["table"]["tables"].items()},
                rejected=sum(bool(v["flags"]) for k,r in rows.items() if k.startswith("flow-")
                             for v in r["levels"][:-1]),
                max_flow=np.max([rows[f"flow-{i}"]["levels"][-1]["residual"] for i in range(16)],axis=0).tolist(),
                max_ode_at_cuts=np.max([rows[f"ode-{i}"]["levels"][0]["residual"] for i in range(16)],axis=0).tolist(),
                flags=flags)


if __name__=="__main__":
    run("observer-writer-code",PARTS,FILES,evaluate,review)
