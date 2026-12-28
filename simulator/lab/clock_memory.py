"""Independent arithmetic checks of issued clock records. No flight solver or training code."""
from math import cos, fsum, isclose, isfinite, pi, sin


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


def losses(values):
    yes,blank=score(values)
    wrong=len(values)-yes-blank
    return [yes,blank,wrong,8*wrong+blank]


def veto(data):
    """Read both physical arms. Check the switch and its shared error control."""
    rows=data["results"]
    audit=data["audit"]
    require(all(b<32 and r<1.e-9 for b,r in rows["shape"]["bounds"].values()))
    for row in rows.values():
        for check in row.get("checks",{}).values():
            require(not check["mismatch"] and max(check["error"],check["defect"])<.01)
    def marks(keys,left="centre",right=None):
        def read(k,key):
            values=[v for p in keys for v in rows[p]["readings"][k][key]]
            require(all(isfinite(v) for v in values))
            return values
        one=read(left,"single")
        result={"single":list(map(round,one))}
        for name,a,b in (("wide","early","late"),("narrow","narrow","other"),
                         ("opposed","full","mirror"),("duplicate","full","copy")):
            pairs=[(round(x),round(y)*(1 if name=="duplicate" else -1))
                   for x,y in zip(read(left,a),read(right or left,b),strict=True)]
            result[name]=[x if x*y>0 else 0 for x,y in pairs]
            result[name+"_pool"]=[x+y for x,y in pairs]
        if right is None:
            require(all(answer(v)==answer(x if abs(x)>1 else 0)
                        for v,x in zip(result["duplicate"],one,strict=True)))
        return result

    new=audit["fresh"]
    totals={}
    for pitch in (64,128):
        keys=[f"{pitch}_{l}_{a}" for l in range(1677,2158,32) for a in (-72,-48,48,72)]
        ref=new["centre"] if pitch==64 else audit["fine"]
        primary=marks(keys)
        scores={k:losses(v) for k,v in primary.items()}
        require(all(ref["scores"][k]==v for k,v in scores.items()))
        require(scores["wide"]==[112,16,0,16] and scores["single"]==[125,2,1,10])
        one=primary["single"]
        bad=[(keys[i//2],i%2) for i,x in enumerate(one) if x and answer(x)!=i%2]
        require(bad==[(f"{pitch}_1709_72",0)])
        require(bad==list(map(tuple,audit["wrong"]["coarse" if pitch==64 else "fine"]["single"])))
        cut=max(abs(x) for i,x in enumerate(one) if x and answer(x)!=i%2)
        require(ref["thresholds"]==[[0,sum(abs(x)<=cut for x in one)],[1,2]])
        totals[str(pitch)]=ref["thresholds"]
        if pitch==64:
            for i in (-1,1):
                for name,r in ((f"offset{i}",None),(f"opposite{i}",f"offset{-i}")):
                    s=marks(keys,f"offset{i}",r)
                    require(all(losses(v)==new[name]["scores"][k] for k,v in s.items()))
                    require(losses(s["opposed_pool"])[2]==(1 if r is None else 41 if i<0 else 38))
            for speed in ("speed95","speed105"):
                require(losses(marks(keys,speed)["wide"])==new[speed]["scores"]["wide"])
    mesh=marks(["mesh"])
    idx=[2*rows["mesh"]["keys"].index(f"{p}_75") for p in (16,32,48,64,80,96,128)]
    for name,expected in (("single",[1]+[-1]*6),("wide",[0]*7)):
        require([int(mesh[name][i]>0)-int(mesh[name][i]<0) for i in idx]==audit["mesh"][name]==expected)
    require(not any(marks(["ambiguous"])["wide"][1::2]))
    # The arms evolve separately after the split. Join actual coasting times
    # with the same preparation indices before scoring the local arrival gate.
    older=[f"old{i}" for i in range(16)]
    times=("before","centre","after")
    skew={}
    for left in times:
        for right in times:
            s=marks(older,left,right)
            skew[left+"_"+right]={k:losses(s[k]) for k in ("duplicate","wide","narrow")}
            if left==right:
                require(all(losses(v)==audit["old"][left]["scores"][k] for k,v in s.items()))
    require(skew["centre_centre"]["wide"]==[116,12,0,12])
    return dict(thresholds=totals,wrong=audit["wrong"]["fine"]["single"],skew=skew)


def guide_rows(rows,pitch):
    blocks=[rows[f"{pitch}_{j}"] for j in range(32 if pitch=="64" else 16)]
    require([key for b in blocks for key in b["keys"]]==
            [pitch+key[2:] for key in launch_keys(internal=True)])
    return blocks


def guide(data):
    """Project actual component momenta again, before and after rounding."""
    audit=data["audit"]
    common=set(range(128))
    for pitch in ("64","96","128"):
        blocks=guide_rows(data["results"],pitch)
        raw={}
        for name in blocks[0]["readings"]:
            values=[]
            separate=[]
            for block in blocks:
                record=block["readings"][name]
                g=record["mode"]
                if not name.startswith("rotation"):
                    require(all(abs(a-b/2**.5)<1.e-14 for a,b in zip(g,(1,-2,1),strict=True)))
                for p,u,v in zip(record["momentum"],record["value"],record["separate"],strict=True):
                    x=sum(a*b for a,b in zip(g,p,strict=True))
                    y=sum(a*round(b) for a,b in zip(g,p,strict=True))
                    require(abs(x-u)<1.e-9 and abs(y-v)<1.e-9)
                    values.append(x)
                    separate.append(y)
            require(len(values)==128 and losses(values)==audit["scores"][pitch][name])
            require(losses(separate)==audit["scores"][pitch+"_separate"][name])
            raw[name]=values
        for speed in ("99","100","101"):
            require(losses(raw[speed])==[126,2,0,2])
            for i in (-1,1):
                gradient=raw[f"gradient{i}_{speed}"]
                require(all(abs(x-y)<1.e-7 for x,y in zip(gradient,raw[speed],strict=True)))
                common.intersection_update(j for j,x in enumerate(gradient) if answer(x)==j%2)
        if pitch=="64":
            require([losses(raw[k])[0] for k in ("active1","active-1")]==[85,88])
    require(len(common)==audit["common"]==126 and max(audit["limits"])<.01)
    require(audit["scores"]["64_separate"]["affine1"]==[128,0,0,0])
    return dict(common=len(common),unresolved=sorted(set(range(128))-common))


def origin(data,guide_record):
    """Integer replay. A symmetric triple with |p0-p1|>1 has a fixed sign."""
    rows=data["results"]
    unit=10**30
    def ticks(x):
        # The guide archive uses Python's shortest round-trip decimal spelling.
        digits,_,e=str(x).partition("e")
        n=len(digits.partition(".")[2])-int(e or 0)
        require(n<29)
        return int(digits.replace(".",""))*10**(30-n)

    def ratio(s):
        a,_,b=s.partition("/")
        return int(a),int(b or 1)

    def quantize(x):
        q,r=divmod(x,unit)
        return q+int(2*r>unit or 2*r==unit and q%2)

    def check(groups,ref):
        # Recompute only records that can cross zero, at every incident tie
        # and on the intervening intervals. Discard all other boundaries.
        edges={0,unit//2,2*unit}
        variable=[]
        fixed=[]
        for group in groups:
            undecided=[]
            wrong=0
            for i,(a,b,c) in enumerate(group):
                require(a==c)
                if abs(a-b)>unit:
                    wrong+=int((a<b)!=bool(i%2))
                else:
                    undecided.append((a,b,(-1)**i))
                    for x in (a,b):
                        edge=(unit//2-x)%unit
                        edges.update((edge,edge+unit))
            variable.append(undecided)
            fixed.append(wrong)
        def scores(offset):
            result=[]
            for subset,wrong in zip(variable,fixed,strict=True):
                values=[s*(quantize(a+offset)-quantize(b+offset)) for a,b,s in subset]
                wrong+=sum(v<0 for v in values)
                blank=values.count(0)
                result.append([128-wrong-blank,blank,wrong])
            return result
        points=sorted(edges)
        best=None
        perfect=safe=maximum=0
        for a,b in zip(points,points[1:]):
            for offset,width in ((a,0),((a+b)//2,b-a)):
                s=scores(offset)
                yes,blank,wrong=map(sum,zip(*s))
                if not width and offset in (0,unit//2):
                    require([yes,blank,wrong]==ref["zero" if not offset else "half"])
                maximum=max(maximum,yes)
                if not wrong:
                    safe+=width
                    perfect+=width if not blank else 0
                    rank=(min(v[0] for v in s),-blank)
                    best=rank if best is None else max(best,rank)
        for k,value in (("perfect",perfect),("safe_fraction",safe)):
            n,d=ratio(ref[k])
            require(2*unit*n==d*value)
        witness=ref["safe"]
        require(best==(witness["worst_correct"],-witness["blanks"]) and maximum==ref["max_correct"])
        n,d=ratio(witness["sample"])
        require(unit*n%d==0 and scores(unit*n//d)==witness["scores"])

    groups=[]
    failures=[]
    for pitch in ("64","96","128"):
        blocks=guide_rows(guide_record["results"],pitch)
        for speed in ("99","100","101"):
            name=pitch+"_"+speed
            group=[tuple(map(ticks,p)) for b in blocks for p in b["readings"][speed]["momentum"]]
            require(len(group)==128)
            check([group],rows[name])
            for i,key in ((99,"2073_-46"),(117,"2137_46")):
                p=group[i]
                gap=min(min(x%unit,-x%unit) for x in p)
                passed=gap>unit//1000
                hard=rows[name]["hard"][key]
                a,b=ratio(hard["gap"])
                require(a*unit==b*gap and passed==hard["passes"])
                if not passed:
                    failures.append(name)
            groups.append(group)
    check(groups,rows["joint"])
    require(failures==data["audit"]["missed_guard"]==["96_101"])
    require(rows["64_100"]["half"]==[128,0,0] and rows["128_100"]["half"]==[126,0,2])
    require(rows["joint"]==data["audit"]["joint"] and rows["joint"]["max_correct"]==1142)
    return dict(safe=rows["joint"]["safe"],guard_failures=failures)


def paired_word(a,b):
    return int(a>0 and b>0)-int(a<0 and b<0)


def coast(data):
    """Distinguish agreement of signs, ordered slots and matched effective phases."""
    rows=data["results"]
    audit=data["audit"]
    require(not data["flags"] and max(audit["limits"])<.01 and not audit["conflicts"])
    require(max(rows["shape"]["worst"])<1.e-7)
    for ports in rows["shape"]["layout"].values():
        for port in ports:
            p=port["path"]
            r=p["relative"]
            u=p["speed"]
            t=p["back"]/(1+p["bias"])+p["lead"]/u
            require(abs(t-port["wait"])<1.e-12 and abs(port["offset"]-r*t/(8*pi))<1.e-12)
            require(abs(port["kinetic"]-(1.e5 if port["contact"]=="single" else 5.e4)*(u*u+r*r))<1.e-8)
            require(abs(port["support_impulse"]-(2.e5*u if p["back"] else 0))<1.e-8)
    modes=("single","copies","shaped","straight","return","tail","fold","bare")
    shared={s:set(range(128)) for s in modes}
    phases={}
    for pitch in ("64","96","128"):
        keys=[f"{pitch}_{l}_{a}" for l in range(1686,2167,32) for a in (-70,-50,50,70)]
        ref=audit["results"][pitch]
        observed={}
        for name,expected in ref["scores"].items():
            values=[v for k in keys for v in rows[k]["readings"][name]]
            observed[name]=values
            require(len(values)==128 and all(isfinite(x) for v in values for x in v))
            if name.startswith("single"):
                signals=[x for x,t in values]
            else:
                flip=name.startswith("shaped") or name in ("cancel","reverse","together")
                signals=[paired_word(round(a),round(-b if flip else b)) for a,b,_,_ in values]
            require(losses(signals)==expected)
        for rate in ("99","100","101"):
            for name in modes:
                seen=observed[name+rate]
                if name=="single":
                    decisions=[answer(a) for a,_ in seen]
                else:
                    decisions=[answer(paired_word(round(a),round(-b if name=="shaped" else b)))
                               for a,b,_,_ in seen]
                shared[name].intersection_update(i for i,d in enumerate(decisions) if d==i%2)
            for long,short in zip(observed["return"+rate],observed["fold"+rate],strict=True):
                for i in (0,1):
                    require(round(long[i])==round(short[i]) and abs(long[i]-short[i])<1.e-7)
                    require(abs(long[i+2]-short[i+2]-4*pi)<1.e-7)
        # Compare +h to +h, whereas the issued port comparison preserves wire order.
        diff=[]
        for (a,b,_,_),(c,d,_,_) in zip(observed["return100"],observed["shaped100"],strict=True):
            diff.append((round(b)!=round(c) or round(a)!=round(-d),max(abs(b-c),abs(a+d))))
        phases[pitch]=[sum(e for e,_ in diff),max(x for _,x in diff)]
        require(ref["scores"]["reverse"][1]-ref["scores"]["cancel"][1]>=20)
    require(audit["common"]=={k:sorted(v) for k,v in shared.items()})
    require(len(shared["return"])==113 and len(shared["straight"])==26 and len(shared["single"])==125)
    require(audit["controls"]["mesh"]["single100"]==[1]+[-1]*6)
    require(audit["controls"]["mesh"]["return100"]==[0]*7)
    require(audit["controls"]["mistake"]["return100"]==[0,-1,0,-1])
    require(audit["results"]["64"]["scores"]["common-1"][2]==30)
    require(audit["results"]["64"]["scores"]["common1"][2]==37)
    return dict(joint={k:len(v) for k,v in shared.items()},phase_aligned=phases,
                common_with_shaped=len(shared["return"]&shared["shaped"]))


def synthesis(data):
    """Check all Fourier moments and reconstruct physical words from individual impulses."""
    rows=data["results"]
    audit=data["audit"]
    shape=rows["shape"]
    require(shape["bound"]<32 and min(shape["spectrum"])>1.e-12)
    for channel,b in (("plus",1/64),("minus",-1/64)):
        profile=shape["channels"][channel]
        w=profile["weights"]
        t=profile["waits"]
        require(len(t)==len(set(t))==len(w)==32 and 0<min(t)<max(t)<8*pi)
        require(abs(fsum(map(abs,w))-(17**.5)/4)<1.e-12)
        for k in range(17):
            require(abs(fsum(a*cos(k*u/4) for a,u in zip(w,t))-1)<1.e-11)
            require(abs(fsum(a*sin(k*u/4) for a,u in zip(w,t))-k*b)<1.e-11)
    require(max(audit["limits"])<.01 and audit["conflicts"]==0)
    flags=[]
    out={}
    for pitch in ("64","128"):
        keys=[f"{pitch}_{l}_{a}" for l in range(1677,2158,32) for a in (-72,-48,48,72)]
        ref=audit["scores"][pitch]
        primary,control,digital,disagreement,changed=[],[],[],[],[]
        peak=0.
        for key in keys:
            v=rows[key]["readings"]
            for target,signals,exits,word in zip(rows[key]["target"],v["signed"],v["exit"],
                                                v["primary"],strict=True):
                raw=list(map(fsum,signals))
                separate=[sum(map(round,y)) for y in signals]
                require(len(signals)==len(exits)==2 and all(len(y)==32 for y in signals+exits))
                require(raw==word["raw"] and separate==word["separate"] and max(map(max,exits))==word["ready"])
                require(min(map(min,exits))>0 and word["marks"]==list(map(round,raw)))
                peak=max(peak,*(abs(x-y) for x,y in zip(raw,target,strict=True)))
                if word["marks"]!=separate:
                    disagreement.append(len(primary))
                primary.append(paired_word(*word["marks"]))
                control.append(paired_word(*map(round,target)))
                digital.append(paired_word(*separate))
                if primary[-1]!=control[-1]:
                    changed.append(len(primary)-1)
        p=ref["primary"]
        require(len(primary)==128 and losses(control)==ref["target"]==[112,16,0,16])
        require(losses(primary)==p["score"] and losses(digital)==p["digital"])
        require(peak==p["peak"] and disagreement==p["separate"] and changed==p["changed"])
        if len(changed)>4 or p["score"][2]>1:
            flags.append(["decisions",pitch])
        if peak>=ref["ordinary"]["peak"]:
            flags.append(["peak",pitch])
        if not disagreement:
            flags.append(["rounding",pitch])
        out[pitch]=dict(score=losses(primary),per_part=losses(digital),changed=changed,peak=peak)
    require(flags==audit["flags"])
    return dict(readings=out,misses=flags)


CHECKS={"present-memory":memory,"present-hold":hold,"present-twins":twins,
        "present-work":work,"present-work-check":work_check,"present-crossing":crossing,
        "present-length":length,"present-return":springs,"present-spectrum":spectrum,
        "present-balance":balance,"present-transit":transit,"present-deflection":deflection,
        "present-internal":internal,"present-veto":veto,"present-guide":guide,
        "present-coast":coast,"present-synthesis":synthesis}
