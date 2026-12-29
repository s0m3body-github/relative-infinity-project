"""Prespecified two-way log scores. No causal inference from EEG alone."""
from collections import Counter
from math import comb, fsum, isfinite, log2
from statistics import mean, median
from struct import unpack


def signs(a,b,width):
    if len(a) != len(b) or len(a) % width:
        raise ValueError("unmatched or incomplete blocks")
    sums = [fsum(a[t:t+width])-fsum(b[t:t+width]) for t in range(0,len(a),width)]
    return tuple(int(y>x) for x,y in zip(sums, sums[1:]))


def loss(train, test):
    return -fsum(n*log2((train[k,y]+.5)/(train[k,0]+train[k,1]+1))
                 for (k,y),n in test.items())


def score(target, source, shift=None):
    counts = []
    for x,z in zip(target,source,strict=True):
        if len(x) != len(z):
            raise ValueError("length")
        offset = 0 if not shift else len(x)//4
        counts.append(Counter(((x[t-2:t], None if shift is None else z[(t-1+offset)%len(x)]),
                               x[t]) for t in range(2,len(x))))
    a,b = counts
    return (loss(a,b)+loss(b,a))/(a.total()+b.total())


def gains(target, source):
    base = score(target,source)
    unshifted = base-score(target,source,False)
    shifted = base-score(target,source,True)
    return unshifted, unshifted-shifted


def entropy(halves):
    data = Counter(x for h in halves for x in h)
    return fsum(w*log2(data.total()/w) for w in data.values())/data.total()


def evaluate_pair(front,back):
    fp, a = gains(back, front)
    pf, b = gains(front, back)
    return dict(fp=fp, pf=pf, adjusted_fp=a, adjusted_pf=b, score=min(a,b),
                entropy=(entropy(front)+entropy(back))/2)


def recording(data):
    if len(data) != 1600000:
        raise ValueError("truncated")
    channels = [unpack("<100000f", data[t:t+400000]) for t in range(0,len(data),400000)]
    if not all(all(map(isfinite,c)) and max(c)>min(c) for c in channels):
        return None
    traces = {}
    for ms in (20,40):
        leads = [[signs(a[t:t+50000], b[t:t+50000], 5*ms) for t in (0,50000)]
                 for a,b in (channels[:2], channels[2:])]
        if any(len(set(h[0]+h[1]))<2 for h in leads):
            return None
        traces[str(ms)] = evaluate_pair(*leads)
    return traces


def common():
    # A forked feedforward tape, completely disconnected output leads.
    # Emit U,V at one instant and delayed copies V,U at the next.
    front,back = [],[]
    for start in (0,250):
        a,b = [],[]
        for n in range(start,start+250):
            u,v = n.bit_count()%2, (n//3).bit_count()%2
            a.extend((u,v))
            b.extend((v,u))
        front.append(tuple(a[:-1]))
        back.append(tuple(b[:-1]))
    return front,back


def compare_pairs(d):
    pos, neg = sum(x>0 for x in d), sum(x<0 for x in d)
    n = pos+neg
    tail = 2*sum(comb(n,k) for k in range(min(pos,neg)+1))
    return dict(pairs=len(d), positive=pos, negative=neg, ties=len(d)-n,
                median=median(d) if d else None, p=min(1., tail/(1<<n)) if n else None)


def contrast(rows, labels, control=False):
    diffs,yes,no = [],[],[]
    missing = eligible = 0
    for subject,z in rows.items():
        first = {k[-1]:v for k,v in z.items() if len(k)==4 and k.startswith("sed")}
        before = {k[-1]:v for k,v in z.items() if k.startswith("sed2") and len(k)==5}
        if not control and first.keys()!=before.keys():
            continue
        eligible += 1
        groups = {"Y":[], "N":[], "?":[]}
        for run,value in (first if control else before).items():
            groups[labels.get(subject+"."+run,"?")].append(value)
        y,n = groups["Y"],groups["N"]
        yes.extend(y)
        no.extend(n)
        missing += len(groups["?"])
        if y and n:
            diffs.append(mean(y)-mean(n))
    pairs = len(yes)*len(no)
    auc = sum((x>y)+.5*(x==y) for x in yes for y in no)/pairs if pairs else None
    return dict(eligible=eligible, yes=len(yes), no=len(no), unlabeled=missing, auc=auc,
                paired_differences=sorted(diffs), **compare_pairs(diffs))


def summarize(rows, labels):
    def contrast_state(reference, other):
        d = []
        for z in rows.values():
            if reference not in z:
                continue
            values = [v for k,v in z.items() if k[:-1]==other or k==other=="EC"]
            if values:
                d.append(z[reference]-mean(values))
        return compare_pairs(d)
    return dict(ec_minus_sed2=contrast_state("EC","sed2"),
                ec_minus_sed=contrast_state("EC","sed"), eo_minus_ec=contrast_state("EO","EC"),
                reports=contrast(rows,labels), control_reports=contrast(rows,labels,True))


def sensitivity(rows, labels):
    # The unlinked positive could belong to any eligible unlabeled awakening.
    # If outside that set the original score is unchanged.
    reported = [contrast(rows,labels)]
    for subject,z in rows.items():
        first = {k[-1] for k in z if k[:-1]=="sed"}
        pre = {k[-1] for k in z if k[:-1]=="sed2"}
        if first != pre:
            continue
        for run in sorted(pre):
            key = subject+"."+run
            if key not in labels:
                reported.append(contrast(rows,{**labels,key:"Y"}))
    return dict(placements=len(reported)-1,
                bounds={k:[min(v[k] for v in reported),max(v[k] for v in reported)]
                        for k in ("pairs","positive","negative","median","auc")})
