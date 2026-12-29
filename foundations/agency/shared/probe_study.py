"""Every installation and transient word, followed by every balanced challenge."""
from collections import Counter
from itertools import product
from math import comb
from .batch import submit,tests
from .arms import majority,step
from .probe import masks,probe,identify,correct,corruptions,FAULT_TESTS

SIZES = range(2,13,2)
PARTS = [str(n)+"-"+str(i) for n in SIZES for i in range(n)]


def fault_test(gate,index):
    cases = 0
    for initial,word in product(range(2), range(32)):
        code = probe(4,gate,FAULT_TESTS,word,initial)["reference"]
        for y in corruptions(code,5):
            if identify(4,FAULT_TESTS,y)!=index:
                raise ArithmeticError("wrong fault correction")
            cases += 1
    return cases


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.shared.test_probe","foundations.agency.shared.test_arms")
    n,index = map(int,k.split("-"))
    gate = majority(n,index)
    allbits = (1<<n)-1
    schedule = masks(n)
    d = len(schedule)
    balanced = []
    for mask in range(1<<n):
        if 2*mask.bit_count()==n:
            balanced.append(mask)
            expected = 1 ^ (mask >> index & 1)
        else:
            expected = int(2*mask.bit_count()>n)
        for b in (0,1):
            if step(gate,0,0,b,mask,n=n)[0] != b ^ expected:
                raise ArithmeticError("mask law")
    unused = set(balanced)-set(schedule)-{allbits^m for m in schedule}
    count = surprise = 0
    codes = set()
    for initial in (0,1):
        history = Counter()
        for word in range(1<<d):
            record = probe(n,gate,schedule,word,initial)
            codes.add(record["reference"])
            history[record["registers"]] += 1
            if record["reference"]!=record["reused"]:
                raise ArithmeticError("reuse failed")
            chosen = identify(n,schedule,record["reference"])
            if chosen!=index:
                raise ArithmeticError("wrong installation")
            # All later inputs revealed after commitment. Both fresh and
            # prepared sources use this same path conditional on the word.
            m = record["final"]
            for mask,u in product(balanced,(0,1)):
                command = correct(chosen,mask,u)
                for b in (0,1):
                    observed = step(gate,m,command,b,mask,n=n)
                    if observed!=step(gate,m,u,b,0,n=n):
                        raise ArithmeticError("physical correction failed")
                    count += 1
                    surprise += int(mask in unused)
        if history!=Counter(range(1<<d)):
            raise ArithmeticError("unexpected information in blind receiver history")
    if len(codes)!=1:
        raise ArithmeticError("private source entered learned code")
    return dict(flags=[], n=n, label=codes.pop(), probes=d, balanced=len(balanced),
                unused=len(unused), transitions=count, withheld=surprise,
                fault=fault_test(gate,index) if n==4 else 0)


def review(rows):
    flags = []
    report = {}
    for n in SIZES:
        trials = [rows[k] for k in PARTS if rows[k]["n"]==n]
        width = (n-1).bit_length()
        found = [len({t["label"] % (1<<k) for t in trials}) for k in range(width+1)]
        total = sum(t["transitions"] for t in trials)
        held = sum(t["withheld"] for t in trials)
        probes = masks(n)
        if (found!=[min(1<<k,n) for k in range(width+1)] or
            any(2*m.bit_count()!=n for m in probes) or
            total!=8*n*(1<<width)*comb(n,n//2) or
            held!=8*n*(1<<width)*(comb(n,n//2)-2*width)):
            flags.append("missing challenge for "+str(n))
        report[str(n)] = dict(masks=list(probes),classes=found,transitions=total,
                              withheld=held,unused_masks=trials[0]["unused"])
    faults = sum(rows[k]["fault"] for k in PARTS)
    if faults!=4*2*32*6 or 4*(1+4)<=2**4:
        flags.append("single fault")
    return dict(flags=flags, tests=rows["tests"]["tests"], report=report,
                decisions=sum(t["transitions"] for t in report.values()),
                withheld=sum(t["withheld"] for t in report.values()), fault_cases=faults)


if __name__=="__main__":
    submit("jointprobe",PARTS,["arms.py","probe.py","test_probe.py","test_arms.py",
                              "probe-plan.md"],evaluate,review)
