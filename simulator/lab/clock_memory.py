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


def launch_keys(internal=False):
    start,amps=(1689,(-74,-46,46,74)) if internal else (1681,(-71,-49,49,71))
    return [f"64_{l}_{a}" for l in range(start,start+512,32) for a in amps]


def transit(data):
    rows=data["results"]
    checks=rows["shape"]["checks"]
    require(checks["1"]["error"]<5.e-10 and checks["1"]["bounds"]["stiffness"]<1 and
            checks["2"]["bounds"]["stiffness"]>1)
    entries={}
    for k in launch_keys():
        require(rows[k]["flags"]==[["unstable","2"]])
        for name,d in rows[k]["readings"].items():
            e,f=d["incoming"]
            require(d["error"]<.01)
            for a,b,w,q in zip(*d["change"],d["value"],d["separate"],strict=True):
                require(abs(w-(a-b+e-f))<1.e-7 and q==round(e+a)-round(f+b))
                entries.setdefault(name,[]).append(w)
                entries.setdefault(name+"_two",[]).append(q)
    scores={name:score(values) for name,values in entries.items()}
    require(all(v==data["audit"]["fresh"][k] for k,v in scores.items()))
    require([scores["1_"+s][0] for s in ("99","100","101")]==[121,121,120])
    require(scores["old_101"]==[90,1] and scores["bias_101"]==scores["bias_99"]==[64,0])
    require(max(entries["bias_101"])<0<min(entries["bias_99"]))
    require(data["audit"]["error"]<.01 and data["audit"]["defect"]<.01)
    return dict(correct_unresolved=scores)


def deflection(data):
    rows=data["results"]
    for kind in ("axial","side"):
        checks=rows["stability"]["checks"]
        z=checks[kind+"2"]
        require(checks[kind+"1"]["lower"]>0 and abs(z["rayleigh"])>1 and
                abs(z["value"]-z["rayleigh"])<1.e-10 and abs(sum(q*q for q in z["v"])-1)<1.e-10)
    raw={}
    for k in launch_keys():
        r=rows[k]["readings"]
        for a,b in zip(r["100"]["kick"],r["mirror"]["kick"],strict=True):
            require(abs(a+b)<1.e-8)
        for name,d in r.items():
            raw.setdefault(name,[]).extend(d["kick"])
    scores={name:score(values) for name,values in raw.items()}
    require(all(v==data["audit"]["fresh"][k] for k,v in scores.items()))
    common=sum(all(answer(raw[s][i])==i%2 for s in ("99","100","101")) for i in range(128))
    require(common==data["audit"]["fresh"]["all"]==119 and scores["angle100"]==[83,0])
    require(all(z==0 for z in rows["matched"]["readings"]["off"]["kick"]))
    require(data["audit"]["error"]<.01 and data["audit"]["defect"]<.01)
    return dict(correct_unresolved=scores,common=common)


def internal(data):
    rows=data["results"]
    for c in rows["shape"]["checks"].values():
        require(c["bound"]<32 and c["error"]<1.e-9)
    raw={}
    for k in launch_keys(internal=True):
        baseline=rows[k]["readings"]["100"]["reduced"]
        for name,d in rows[k]["readings"].items():
            v,c,r=d["entry"]
            for a,b,x,y,w,z in zip(d["left"],d["right"],d["kinetic1"],d["kinetic2"],
                                    d["reduced"],baseline,strict=True):
                require(abs(a+b-2.e5*c)<1.e-7 and abs(a-b-w)<.01)
                require(abs((x-y)-(a-b)*(a+b)/2.e5)<1.e-7 and x>0 and y>0)
                if name.startswith("common"):
                    require(v==1 and r==0 and abs(c)==.0001 and abs(a-b-z)<.01)
                raw.setdefault(name,[]).append(a-b)
    scores={name:score(values) for name,values in raw.items()}
    require(all(v==data["audit"]["fresh"][k] for k,v in scores.items()))
    require(scores["100"]==scores["common1"]==scores["common-1"])
    flags=[]
    if scores["100"][0]<120 or min(scores["99"][0],scores["101"][0])<116:
        flags.append("internal forecast")
    if scores["100"][0]<=scores["removed"][0]:
        flags.append("trace forecast")
    require(data["audit"]["flags"]==flags and data["audit"]["boost"]<1.e-7)
    require(max(data["audit"]["limits"])<.01 and rows["inactive"]["variation"]<.001)
    return dict(correct_unresolved=scores,forecasts=flags)


def sweep(data,previous):
    """Rebuild the nine intersections with the earlier coarse and eight fine pairs."""
    audit=data["audit"]
    keys=launch_keys(internal=True)
    histories={(k,i) for k in keys for i in (0,1)}
    surviving=histories.copy()
    changes=[]
    base={}
    unresolved=set()
    seen=set()
    for pitch in ("64","96","128"):
        rows={}
        for k in keys:
            p=pitch+k[2:]
            reuse=pitch=="64" or pitch=="128" and k.split("_")[1] in ("1721","2169")
            require((p in data["results"])!=reuse)
            rows[k]=(previous if reuse else data)["results"][p]
            seen.add(p)
        for speed in ("99","100","101"):
            record=audit["results"][pitch+"_"+speed]
            lost=[]
            signed=[]
            for k,row in rows.items():
                r=row["readings"][speed]
                for b,(a,c,q) in enumerate(zip(r["left"],r["right"],r["reduced"],strict=True)):
                    y=a-c
                    require(abs(y-q)<.01 and answer(y)==answer(q))
                    signed.append(y*(1-2*b))
                    if answer(y)!=b:
                        lost.append([k,b,y])
                        surviving.discard((k,b))
                    if pitch=="64":
                        base[speed,k,b]=y
                        if speed=="100" and answer(y)==-1:
                            unresolved.add((k,b))
                    elif answer(y)!=answer(base[speed,k,b]):
                        changes.append([pitch,speed,k,b,base[speed,k,b],y])
            require(len(signed)==128 and min(signed)==record["minimum"] and lost==record["lost"])
            require([128-len(lost),sum(answer(w)<0 for _,_,w in lost)]==record["score"])
    require(len(seen)==192 and changes==audit["changed"] and len(surviving)==audit["common"])
    persistent=unresolved & {(k,b) for k,b,_ in audit["results"]["128_100"]["lost"]}
    require(len(unresolved)==2 and sorted(unresolved)==sorted(map(tuple,audit["ambiguous"])))
    require(sorted(persistent)==sorted(map(tuple,audit["persistent"])))
    require(len(surviving)==126 and not changes and persistent==unresolved)
    for speed in ("99","100","101"):
        for k,b,y in audit["results"]["128_"+speed]["lost"]:
            require(b==1 and -.5<base[speed,k,b]<0<y<.5)
    flags=(["all nine"] if len(surviving)<120 else [])+([] if persistent else ["ambiguity"])
    require(flags==audit["flags"] and max(audit["limits"])<.01 and max(audit["drift"])<.005)
    return dict(common=len(surviving),changes=len(changes),persistent=len(persistent))


CHECKS={"present-memory":memory,"present-hold":hold,"present-twins":twins,
        "present-work":work,"present-work-check":work_check,"present-crossing":crossing,
        "present-length":length,"present-return":springs,"present-spectrum":spectrum,
        "present-balance":balance,"present-transit":transit,"present-deflection":deflection,
        "present-internal":internal}
