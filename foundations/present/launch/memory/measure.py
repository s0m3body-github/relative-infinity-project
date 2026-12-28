"""Sample the detector record before giving data to inference."""
from math import isfinite
from pathlib import Path
from ..impact.assess import binary

D=Path(__file__).parent


def unpack(lines):
    def row(line,tag,length):
        name,*values=line.split()
        ans=list(map(float,values))
        if name!=tag or not all(map(isfinite,ans)) or len(ans)!=length:
            raise ValueError("invalid flight")
        return ans
    t0,*passive=row(lines[0],"R",18)
    t1,*loaded=row(lines[-2],"R",18)
    energy,reserve,largest,work,reaction,*release=row(lines[-1],"M",21)
    a=[row(line,"A",6) for line in lines[1:-2]]
    if not {0,24,48,72,96,120,144,t1}.issubset({r[0] for r in a}):
        raise ValueError("missing checkpoint")
    totals=[[e+h,q,p+impulse] for _,e,q,p,h,impulse in a]
    drift=[max(abs(v-x) for v in column) for x,column in zip(totals[0],zip(*totals))]
    return dict(passive=passive,loaded=loaded,release=release,times=[t0,t1],accounts=a,
                disturbance=max(abs(y-x) for x,y in zip(passive,loaded)),drift=drift,
                energy=energy,reservoir=reserve,peak=largest,work=work,impulse=reaction,
                exchange_error=energy+reserve+work)


def trial(n,eighth,amplitude,mode):
    lines=binary("../memory/memory.cpp",[n,eighth,amplitude,mode]).splitlines()
    starts=[i for i,line in enumerate(lines) if line.startswith("M ")]
    if len(starts)!=2 or starts[-1]!=len(lines)-1:
        raise ValueError("lost age")
    a,b=unpack(lines[:starts[0]+1]),unpack(lines[starts[0]+1:])
    flags=[]
    if mode=="reset" and a!=b:
        flags.append("identical inputs")
    if mode!="omit" and max(*a["drift"],*b["drift"])>=.005:
        flags.append("balances")
    if mode=="omit" and max(a["disturbance"],b["disturbance"]):
        flags.append("one way")
    return dict(states=[a,b],flags=flags)
