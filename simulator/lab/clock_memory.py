"""Independent arithmetic checks of issued clock records. No flight solver or training code."""
from math import isclose, isfinite


def require(condition):
    if not condition:
        raise ValueError("Changed material clock evidence")


def answer(w):
    require(isfinite(w))
    return -1 if not round(w) else int(w<0)


def score(work):
    labels=[answer(w) for w in work]
    return [sum(x==i%2 for i,x in enumerate(labels)),labels.count(-1)]


def memory(data):
    audit=data["audit"]
    expected={"release_all_direct":256,"release_all_direct_wait":164,
              "release_all_both":253,"release_all_both_wait":255,"passive_old_direct":165}
    for method,n in expected.items():
        decisions=audit["blind"][method]["decisions"]
        require(len(decisions)==128 and all(len(pair)==2 for pair in decisions.values()))
        require(sum(x[0]==i for pair in decisions.values() for i,x in enumerate(pair))==n==audit["counts"][method])
    rows=data["results"]
    for key in ("normal","omit"):
        old=rows["32_448_8_"+key]["states"][1]
        loss=abs(old["energy"]+old["reservoir"]+old["work"])
        require(loss<1e-10 if key=="normal" else loss>1.e-6)
    require(audit["prior_error"]<1.e-9)
    return dict(correct=expected)


def hold(data):
    checks={"full":404,"four":286,"common":0,"drift":0}
    hits={}
    for mode,m in checks.items():
        n=0
        for i in range(64):
            records=data["results"][str(i)]["records"]
            require(len(records)==2)
            for pair in records.values():
                for age,s in enumerate(pair):
                    d=s[mode]
                    a,b=d["intervals"]
                    require(all(0<=lo<=hi for lo,hi in (a,b)))
                    def clear(hi,lo):
                        r=lo-hi-m*m
                        return r>0 and r*r>4*m*m*hi
                    label=0 if clear(a[1],b[0]) else 1 if clear(b[1],a[0]) else -1
                    require(label==d["answer"])
                    n+=label==age
        require(n==data["audit"]["blind"][mode]["correct"])
        hits[mode]=n
    require(hits==dict(full=256,four=252,common=256,drift=78))
    return dict(correct=hits)


def twins(data):
    pairs=[]
    for row in data["results"].values():
        pairs.extend(v for k,v in row.get("records",{}).items() if k.startswith("48_") and
                     abs(int(k.split("_")[2]))==6)
    require(len(pairs)==64)
    def count(k,i):
        return sum(x[k][i]==j for p in pairs for j,x in enumerate(p))
    require([count("16",3),count("64",0),count("paired",8),count("broken",8)]==[128,15,128,88])
    require(data["audit"]["reset"]==6 and data["audit"]["extra"]["64"]["right"][-1]==62)
    return dict(three_references=128,broken=88)


def work(data):
    rows=data["results"]
    counts={}
    for name in ("blocks","full"):
        signals=[]
        for k,r in rows.items():
            if "flight" in r:
                for s in r["records"][k]:
                    v=s[name]
                    w=(v["energy"]-1.e-5)*1.e10
                    require(v["answer"]==answer(w) and v["defect"]<1e-15)
                    signals.append(w)
        require(len(signals)==128)
        counts[name]=score(signals)
    require(counts==dict(blocks=[110,1],full=[127,0]) and data["audit"]["flags"]==["work forecast"])
    require(rows["851_75"]["records"]["851_75"][0]["full"]["answer"]==1)
    return dict(correct_unresolved=counts)


def work_check(data):
    rows=data["results"]
    fresh=[rows[k]["records"][k][0] for k in ("16_75","32_75","48_75","80_75","96_75","128_75")]
    fresh.insert(3,rows["same1"]["records"]["851_75"][0])
    for i,r in enumerate(fresh):
        w=r["work"]
        require(isclose(w["even"]+w["odd"],w["full"],abs_tol=1.e-8))
        require((w["full"]>0 if i==0 else w["full"]<0) and r["immediate_margin"]>0)
    require(data["audit"]["scores"]["immediate"]==[128,0])
    return dict(work=[s["work"]["full"] for s in fresh])


def crossing(data):
    rows=data["results"]
    adverse={m+"_cubic_one" for m in ("full","position","blocks","reversed","even","odd")}
    require(data["flags"]=={k:["apparatus"] for k in adverse})
    for k,r in rows.items():
        if k in ("baseline","tests"):
            continue
        require(score(r["work"])==r["score"] and [answer(w) for w in r["work"]]==r["labels"])
        require(min(r["duration"])>0 and r["smallest"]>0 and max(r["discrepancy"])<.01)
        if k.startswith("energy_loop_"):
            require(r["score"]==[0,128])
        if k in adverse:
            require(r["controls"]["scale"]>1e-6 and r["controls"]["omitted_decisions"]==[0,128])
    require(rows["full_cubic_sixteenth"]["score"]==[128,0] and rows["full_cubic_one"]["score"]==[70,0])
    return dict(preserved_controls=sorted(adverse))


def length(data):
    rows=data["results"]
    for name in ("full","position","blocks","energy","null","reversed","even","odd"):
        require(all(0<=dw<1.e-6 and 0<=dt<1.e-9 for dw,dt in rows[name]["diffs"]))
    for i in range(1,49):
        r=rows[str(i)]
        require((r["minimum"][0]>.5)==(r["score"]==[128,0])==(i in (15,16,17)))
    mesh=rows["mesh"]["known"]
    require(min(mesh[:5])>.5 and max(mesh[5:])<-.5)
    return dict(sixteenth_mesh=mesh)


def reserved(data,keys,modes):
    rows=data["results"]
    counts={}
    for m in modes:
        w=[]
        for k in keys:
            z=rows[k][m]
            require(len(z["work"])==2 and score(z["work"])==z["score"])
            if "discrepancy" in z:
                require(z["discrepancy"]<=.01 and z["defect"]<=.01 and z["minimum"]>0)
            w.extend(z["work"])
        counts[m]=score(w)
        require(counts[m]==data["audit"]["primary"][m]["score"])
    return counts


def springs(data):
    keys=[f"64_{l}_{a}" for l in range(843,1084,16) for a in (-65,-55,55,65)]
    counts=reserved(data,keys,("sections","backwards","abrupt","fast","unit","blocks"))
    require(counts["sections"]==[94,5] and counts["backwards"]==[66,4] and
            counts["abrupt"]==counts["fast"]==[128,0])
    require(data["audit"]["flags"]==["temporary springs"] and data["audit"]["first"]["error"]<.001)
    return dict(correct_unresolved=counts)


def spectrum(data):
    keys=[f"64_{l}_{a}" for l in range(1669,2150,32) for a in (-73,-47,47,73)]
    counts=reserved(data,keys,("contact","linear","sections","fast","abrupt"))
    require(counts["contact"]==[110,2] and counts["linear"]==[123,1] and counts["fast"]==[128,0])
    require(all(err<1e-12 and delta<.001 for err,delta in data["results"]["linear"]["checks"]))
    require(data["audit"]["flags"]==["spectrum forecast"] and data["audit"]["bound"]<1)
    return dict(correct_unresolved=counts)


def balance(data):
    rows=data["results"]
    keys=[f"64_{l}_{a}" for l in range(1675,2156,32) for a in (-68,-52,52,68)]
    signal=[]
    two=[]
    unsplit=[]
    for k in keys:
        left=rows[k]["arms"]["plus"]["work"]
        right=rows[k]["arms"]["minus"]["work"]
        single=rows[k]["arms"]["single"]["work"]
        measured=rows[k]["balanced"]["work"]
        for a,b,u,d in zip(left,right,single,measured,strict=True):
            require(abs(2*a-u)<1.e-6 and abs(a-b-d)<1.e-8)
            signal.append(d)
            two.append(round(a)-round(b))
            unsplit.append(u)
    counts=dict(balanced=score(signal),two=score(two),single=score(unsplit))
    require(len(signal)==128 and all(data["audit"]["fresh"][k]==v for k,v in counts.items()))
    require(all(x==0 for x in rows["matched"]["balanced"]["work"]))
    errors=[]
    for g in (1,2,4):
        runs=[rows[f"gain{i}_{g}"] for i in range(8)]
        errors.append([max(abs(x-y) for r in runs for x,y in zip(
            (r["arms"] if m=="single" else r)[m]["work"],r["linear"],strict=True))
                       for m in ("single","balanced")])
        require(errors[-1]==data["audit"]["prior"][str(g)]["errors"])
    flags=[]
    if counts["balanced"][0]<116 or counts["balanced"][0]<=counts["single"][0]:
        flags.append("balanced forecast")
    for a,b in zip(errors,errors[1:]):
        if a[1]*b[0]>=a[0]*b[1]:
            flags.append("order")
    require(flags==data["audit"]["flags"])
    return dict(correct_unresolved=counts,errors=errors)


CHECKS={"present-memory":memory,"present-hold":hold,"present-twins":twins,
        "present-work":work,"present-work-check":work_check,"present-crossing":crossing,
        "present-length":length,"present-return":springs,"present-spectrum":spectrum,
        "present-balance":balance}
