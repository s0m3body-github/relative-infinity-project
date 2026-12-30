"""Graded brain states with an evoked-complexity reading, and a grid over synapse and fibre loss."""
import json
from math import log2,pi,sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
RECIPES = HERE.parents[3]/"rip_queue/recipes"
STATE,LIFE = "agency-index-graded-run","agency-index-life-run"
grid = lambda n:dict(part=json.loads((RECIPES/f"{n}.json").read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"graded.py":sha(HERE/"graded.py")}
MODULES,SIZE,K,BETWEEN = 8,64,8,.25
CORE = MODULES*SIZE
MEM,ETA,MEMORY,SENSE = 64,1/64,.5,.5
BURN,WINDOW,TRIALS,NETWORKS = 128,512,1000,3
STRENGTH,DRIVE,SEED,SHORT,LATE = .5,.5,20270102,4,64
PULSE,PROBE,PROBED = 32,64,40
# world path, memory write, factor on every coupling, factor on the last module's input, delay of the world path.
# The noise strength is the same in every state.
STATES = {"awake":(1,1,1.,1.,24),"dream":(0,0,1.,.25,24),"dream_frontal":(0,0,1.,1.,24),"lucid":(0,1,1.,1.,24),
          "paralysed":(0,1,1.,1.,24),"amnesia":(1,0,1.,1.,24),"sedated":(1,1,.5,1.,24),"deep":(1,1,.25,1.,24),
          "awake_slow_world":(1,1,1.,1.,48)}
LIFE_GAIN = .6
# Published readings used only to place and compare. Sources are in lifecycle.json.
SEVOFLURANE = {"25 years":2.6,"76 years":1.45,"children 1-12 years":2.5}
MAPLESON = 10**(-.00269*51)
PLACED = {"adult":("1","1"),"80 years, synapse density 9.56/11.05 and fibre length -45%":("0.875","0.55"),
          "1-2 years, synapse density +50%, fibres complete":("1.5","1"),"1-2 years, fibres at 0.8":("1.5","0.8"),
          "amnestic impairment, synapses -36%, fibres as at 80":("0.64","0.55"),"mild Alzheimer, synapses about -55%, fibres as at 80":("0.5","0.55")}


def build(gain,synapses,fibres,rng):
    W = np.zeros((CORE,CORE))
    for i in range(CORE):
        home = i//SIZE
        for _ in range(round(K*synapses)):
            if rng.random()<BETWEEN:
                if rng.random()>=fibres:
                    continue
                m = (home+rng.integers(1,MODULES))%MODULES
            else:
                m = home
            W[i,m*SIZE+rng.integers(SIZE)] += rng.normal()*gain/sqrt(K)
    return W,rng.normal(size=(SIZE,SIZE)),rng.normal(size=(MEM,CORE)),rng.normal(size=(CORE,MEM))


def phrases(bits):
    seen,word,count = set(),b"",0
    for i in range(len(bits)):
        word += bits[i:i+1]
        if word not in seen:
            seen.add(word)
            count += 1
            word = b""
    return count


def network(state,gain,synapses,fibres,rng,noise,probe):
    world,write,factor,frontal,delay = state
    W,A,P,Q = build(gain,synapses,fibres,rng)
    bias = 1.e-6*rng.normal(size=CORE)
    phase = noise.uniform(0,2*pi,size=(TRIALS,1))
    target = np.zeros(CORE)
    target[:SIZE] = DRIVE
    def step(x,m,buf,z,t):
        h = factor*(x@W.T)+factor*MEMORY*(m@Q.T)/sqrt(MEM)
        h[:,-SIZE:] *= frontal
        h += bias+STRENGTH*z+target*np.sin(2*pi*t/32+phase)
        h[:,:SIZE] += factor*world*SENSE*buf[t%delay]
        x = np.where(h>=0,1.,-1.)
        buf[t%delay] = x[:,-SIZE:]@A.T/sqrt(SIZE)
        return x,(1-ETA)*m+ETA*write*np.tanh(x@P.T/sqrt(CORE))
    a,m,buf = noise.choice((-1.,1.),size=(TRIALS,CORE)),np.zeros((TRIALS,MEM)),np.zeros((delay,TRIALS,SIZE))
    for t in range(BURN):
        a,m = step(a,m,buf,noise.normal(size=(TRIALS,CORE)),t)
    b,mb,bufb = a.copy(),m.copy(),buf.copy()
    rows = np.arange(TRIALS)
    site = noise.integers(CORE,size=TRIALS)
    late,duration = np.zeros(TRIALS),np.zeros(TRIALS)
    for t in range(WINDOW):
        za = noise.normal(size=(TRIALS,CORE))
        zb = za.copy()
        if t==0:
            zb[rows,site] *= -1
        a,m = step(a,m,buf,za,BURN+t)
        b,mb = step(b,mb,bufb,zb,BURN+t)
        back = (a!=b)[rows,site]
        if t==0:
            used = float(back.mean())
        if t>SHORT:
            duration += t*back
        if t>LATE:
            late += back
    won = late>0
    out = dict(used=used,duration=float(duration.mean()),late_returns=float(late.mean()),won=float(won.mean()),
               duration_when_won=float(duration[won].mean()) if won.any() else 0.,
               duration_median=float(np.median(duration)),duration_90=float(np.quantile(duration,.9)))
    if probe:
        # A strong pulse into one module, read as the complexity of the pattern of differences it leaves.
        b,mb,bufb = a.copy(),m.copy(),buf.copy()
        b[:,3*SIZE:3*SIZE+PULSE] *= -1
        frames = []
        for t in range(PROBE):
            z = noise.normal(size=(TRIALS,CORE))
            a,m = step(a,m,buf,z,BURN+WINDOW+t)
            b,mb = step(b,mb,bufb,z,BURN+WINDOW+t)
            frames.append((a!=b)[:PROBED])
        frames = np.array(frames).transpose(1,0,2)
        raw,norm,extent = [],[],[]
        for f in frames:
            bits = f.astype(np.uint8).tobytes()
            c,n,p = phrases(bits),f.size,float(f.mean())
            raw.append(c*log2(n)/n)
            h = -p*log2(p)-(1-p)*log2(1-p) if 0<p<1 else 0.
            norm.append(c*log2(c)/(n*h) if h else 0.)
            extent.append(float(f[-16:].any(axis=0).mean()))
        out.update(evoked_complexity=float(np.mean(raw)),evoked_complexity_normalised=float(np.mean(norm)),
                   evoked_late_extent=float(np.mean(extent)))
    return out


def run(part):
    kind,*p = part.split(":")
    if kind=="state":
        state,gain,synapses,fibres = STATES[p[0]],float(p[1]),1.,1.
    else:
        synapses,fibres,factor = map(float,p)
        state,gain = (1,1,factor,1.,24),LIFE_GAIN
    nets = [network(state,gain,synapses,fibres,np.random.default_rng([SEED,i]),
                    np.random.default_rng([SEED,i,sum(map(ord,part))]),kind=="state") for i in range(NETWORKS)]
    z = {k:float(np.mean([x[k] for x in nets])) for k in nets[0]}
    z["duration_scatter"] = float(np.std([x["duration"] for x in nets]))
    return z


def states():
    data,ids = collect(STATE,grid(STATE),lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    out = {}
    for gain in sorted({p.split(":")[2] for p in rows}):
        unit = rows[f"state:awake:{gain}"]
        out[gain] = {s:dict(index=rows[f"state:{s}:{gain}"]["duration"]/unit["duration"],
                            won=rows[f"state:{s}:{gain}"]["won"],
                            evoked_complexity=rows[f"state:{s}:{gain}"]["evoked_complexity"],
                            evoked_complexity_over_awake=rows[f"state:{s}:{gain}"]["evoked_complexity"]/unit["evoked_complexity"],
                            evoked_late_extent=rows[f"state:{s}:{gain}"]["evoked_late_extent"]) for s in STATES}
    published = dict(awake=.53,dream=.48,sedated=None,deep=.25)
    return dict(sources=SOURCES,inputs=ids,by_core_gain=out,raw=rows,
                published_complexity_maximum=published,author_anchors=dict(awake=1,dream=(.1,.6)),
                scope="Toy core with a slow store and a delayed world path. lucid and paralysed are the same toy state. "
                      "awake_slow_world doubles a pure transport delay and is an adverse control for duration weighting. "
                      "The evoked complexity is a phrase count of the difference pattern after a pulse, not the clinical index.")


def life():
    data,ids = collect(LIFE,grid(LIFE),lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    cells = sorted({tuple(p.split(":")[1:3]) for p in rows})
    factors = sorted({p.split(":")[3] for p in rows},key=float,reverse=True)
    unit = rows["life:1:1:1"]["duration"]
    table = {}
    for s,f in cells:
        v = [rows[f"life:{s}:{f}:{x}"]["duration"]/unit for x in factors]
        cross = None
        for i in range(1,len(v)):
            if v[i-1]>.1>=v[i]:
                x0,x1 = float(factors[i-1]),float(factors[i])
                y0,y1 = np.log(v[i-1]),np.log(max(v[i],1.e-12))
                cross = float(x0+(x1-x0)*(np.log(.1)-y0)/(y1-y0))
        if cross is None and v[0]<=.1:
            cross = 1.
        table[f"{s}:{f}"] = dict(index=v[0],by_factor=dict(zip(factors,v)),collapse_factor=cross,
                                 dose=None if cross is None else 1/cross-1)
    placed = {n:dict(cell=":".join(c),**table[":".join(c)]) for n,c in PLACED.items()}
    adult = placed["adult"]["dose"]
    for z in placed.values():
        z["dose_over_adult"] = None if None in (z["dose"],adult) or not adult else z["dose"]/adult
    return dict(sources=SOURCES,inputs=ids,unit="waking duration-weighted returns at full synapses and fibres",
                grid=table,placed=placed,
                published=dict(sevoflurane_percent=SEVOFLURANE,old_over_young_fragen=1.45/2.6,
                               old_over_young_mapleson_51_years=MAPLESON,children_over_25_years=2.5/2.6),
                assumptions=["The placement of ages on synapse and fibre factors is ours.",
                             "A dose d scales every coupling by 1/(1+d). The collapse is the factor at which the index is a tenth of the adult unit.",
                             "Lost fibres remove links between modules. Synapse density scales the number of inputs per unit."],
                scope="No development of memory, conduction speed or neuromodulation is modelled.")


if __name__=="__main__":
    if len(sys.argv)>2:
        evidence("reading",dict(parameters=dict(part=sys.argv[2]),sources=SOURCES,row=run(sys.argv[2])))
    else:
        evidence("summary",states() if sys.argv[1]=="states" else life())
    verdict("diagnostic")
