"""A text sampler fed with open random numbers: how long does one sampled character stay decided?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
ROOT = HERE.parents[3]
NAME = "agency-index-sampler-run"
RECIPE = ROOT/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
TEXTS = ("research.md","foundations/five_dimensional_model/five_dimensional_process_model.md",
         "foundations/five_dimensional_model/hajduch_in_plain_words.md","foundations/five_dimensional_model/local_rate_and_echoes.md")
SOURCES = {"sampler.py":sha(HERE/"sampler.py"),**{t:sha(ROOT/t) for t in TEXTS}}
LETTERS = "abcdefghijklmnopqrstuvwxyz .,"
ORDERS,HEATS = (1,2,3,4,6,8,12),(1.,.7)
TRIALS,STEPS,WARM = 256,4096,64
LAGS = (4,16,64,256,1024,4095)
# The author asked that a language model with a quantum sampler be left undecided and read off. No such model runs on the
# nodes. This is the smallest sampler of the same kind: the next character is drawn from the counts that followed the last k
# characters in about 100,000 characters of the project's own prose, with shorter contexts where a context was never seen.
# The whole state of the sampler is its last k characters. Two copies start from one state and receive the same random
# numbers, except for the one that draws the character at step 0. Decided: the two copies have different last k characters.
# The reset of the entry point puts the first copy's character back at step 0 of the second, half a context later.
# Written before the run, at heat 1. (1) The number of steps after which half of the trials have become the same again
# grows at least tenfold from k = 1 to k = 4. (2) At k = 1 fewer than 0.05 of the trials still differ after 256 steps.
# (3) At k of 4 and more the reset leaves at least half as many trials differing after 64 steps as no reset: what the
# character decided has moved on into later characters. Orders 8 and 12 mostly replay the text and are not forecast.
FORECAST = dict(growth=10.,short_memory=.05,reset_share=.5)


def corpus():
    text = " ".join((ROOT/t).read_text() for t in TEXTS).lower()
    text = "".join(c if c in LETTERS else " " for c in text)
    return " ".join(text.split())


def tables(text,order,heat):
    counts = [{} for _ in range(order+1)]
    code = {c:i for i,c in enumerate(LETTERS)}
    for i in range(len(text)):
        for k in range(min(order,i)+1):
            counts[k].setdefault(text[i-k:i],np.zeros(len(LETTERS)))[code[text[i]]] += 1
    out = []
    for level in counts:
        d = {}
        for ctx,c in level.items():
            p = c**(1/heat)
            d[ctx] = np.cumsum(p/p.sum())
        out.append(d)
    return out


def draw(model,past,u):
    for k in range(len(model)-1,-1,-1):
        c = model[k].get(past[len(past)-k:] if k else "")
        if c is not None:
            return LETTERS[min(int(np.searchsorted(c,u,side="right")),len(LETTERS)-1)]


def run(part):
    order,heat,seed = part.split(":")
    k,heat = int(order),float(heat)
    text = corpus()
    model = tables(text,k,heat)
    rng = np.random.default_rng([20273400+int(seed),k,int(10*heat)])
    marks = {l:i for i,l in enumerate(LAGS)}
    differ = {w:np.zeros(len(LAGS)) for w in ("kept","reset")}
    same_again = {w:[] for w in ("kept","reset")}
    took,back = 0,max(1,k//2)
    for trial in range(TRIALS):
        start = int(rng.integers(len(text)-k-1))
        a = text[start:start+k]
        for u in rng.random(WARM):
            a += draw(model,a,u)
        us,other = rng.random(STEPS),rng.random()
        first = draw(model,a,us[0])
        if draw(model,a,other)==first:
            continue                                   # the other number drew the same character: no event
        took += 1
        for w in ("kept","reset"):
            x,y,merged = a+first,a+draw(model,a,other),None
            for t in range(1,STEPS):
                if w=="reset" and t==back:
                    y = y[:len(a)]+first+y[len(a)+1:]
                x += draw(model,x,us[t])
                y += draw(model,y,us[t])
                d = x[-k:]!=y[-k:]
                if t in marks:
                    differ[w][marks[t]] += d
                if not d and merged is None and not (w=="reset" and t<back):
                    merged = t
                    break                              # identical states and identical numbers from here on
            same_again[w].append(merged if merged is not None else STEPS)
    entropy = -sum(float(np.diff(np.concatenate(([0.],c)))@np.log2(np.maximum(np.diff(np.concatenate(([0.],c))),1e-300))) for c in model[min(k,2)].values())/len(model[min(k,2)])
    return dict(events=took,trials=TRIALS,contexts=len(model[-1]),characters=len(text),mean_entropy_bits_at_two=entropy,
                still_differing={w:(differ[w]/max(took,1)).tolist() for w in differ},
                steps_until_the_same=same_again)


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    table = {}
    for key,v in cells.items():
        n = sum(x["events"] for x in v)
        times = {w:np.concatenate([x["steps_until_the_same"][w] for x in v]) for w in ("kept","reset")}
        table[key] = dict(events=n,contexts_seen=v[0]["contexts"],characters=v[0]["characters"],lags=list(LAGS),
                          still_differing={w:(sum(np.array(x["still_differing"][w])*x["events"] for x in v)/max(n,1)).tolist() for w in ("kept","reset")},
                          half_the_same_after={w:float(np.median(t)) for w,t in times.items()},
                          never_the_same_within_4096={w:float((t>=STEPS).mean()) for w,t in times.items()})
    f = FORECAST
    half = {k:table[f"{k}:1.0"]["half_the_same_after"]["kept"] for k in ORDERS}
    at = lambda k,w,lag:table[f"{k}:1.0"]["still_differing"][w][LAGS.index(lag)]
    checks = dict(half_the_same_after=half,growth_one_to_four=half[4]/max(half[1],1e-9),differing_after_256_at_one=at(1,"kept",256),
                  reset_share_after_64={k:at(k,"reset",64)/max(at(k,"kept",64),1e-9) for k in ORDERS},
                  cooler_sampler_half_the_same_after={k:table[f"{k}:0.7"]["half_the_same_after"]["kept"] for k in ORDERS})
    checks["forecast_met"] = dict(growth=checks["growth_one_to_four"]>=f["growth"],short=checks["differing_after_256_at_one"]<f["short_memory"],
                                  moved_on=all(checks["reset_share_after_64"][k]>=f["reset_share"] for k in ORDERS if k>=4))
    return dict(sources=SOURCES,inputs=ids,key="characters of context : heat of the sampler",table=table,checks=checks,forecast=FORECAST,
                scope="A character sampler built from about 100,000 characters of project prose in 29 symbols. Two copies receive the same "
                      "random numbers after one differing draw. This reads the second factor of the index, what one open draw still "
                      "decides later, for the smallest sampler of the kind. It is no reading of a large language model, whose context "
                      "is thousands of tokens and whose distributions are far less sharp than replayed text.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
