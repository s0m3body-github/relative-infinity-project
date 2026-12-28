"""An expendable actuator can report the consequence of an otherwise lethal command."""
from fractions import Fraction as F

from .policy import Plan, mix
from .forward import operate
from .batch import plain, submit, tests
from ..reliance.channel import EVENT, CORRECT

MODES = ("full","hit","life","mute")
PRIORS = [F(i,16) for i in range(17)]+[F(6,7),F(48,49),F(49,50)]
PARTS = [f"p{i}" for i in range(len(PRIORS))]+[
    f"{code}{h}" for h in range(2,21) for code in ("a","b","m")]


def pair(p,mode):
    hit = F(7,32)*max(0,7*p-6)
    death = F(1,2)*max(0,F(49,8)*p-6)
    extra = dict(full=hit+death,hit=hit,life=2*death,mute=0)[mode]
    return F(49,64)*(1+F(7,128)*extra)


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.calibration.test_load")
    code,i = k[0],int(k[1:])
    h,p = (2,PRIORS[i]) if code=="p" else (i,F(1,2))
    keep = code!="m"
    stock = 2 if code=="b" else 1
    flags = []
    without = Plan(keep).score(h,p)
    passive = F(7,8)**h
    rows = {}
    for mode in MODES:
        plan = Plan(keep,mode)
        table = plan.compile(h,p,stock)
        out = operate(table,keep,mode)
        score = mix(out["score"],p)
        if score!=plan.score(h,p,stock) or out!=operate(table,keep,mode,True):
            flags.append(["execution",mode])
        if max(out["used"])>stock or max(out["fuel"])>3*h:
            flags.append(["supplies",mode])
        if h==2 and score!=pair(p,mode):
            flags.append(["cut",mode])
        if score<without or (mode=="mute" and score!=without):
            flags.append(["baseline",mode])
        rows[mode] = dict(score=score,gain=score-without,price=1-without/score,
                          birth=EVENT*CORRECT*score,execution=out,
                          size=max(map(len,table)),first=table[0],
                          spares=mix(out["used"],p),fuel=mix(out["fuel"],p))
        if mode=="full" and code=="a":
            rows[mode]["table"] = table
    if max(z["score"] for z in rows.values())!=rows["full"]["score"]:
        flags.append("information")
    return plain(dict(flags=flags,h=h,p=p,keep=keep,stock=stock,passive=passive,
                      without=without,arms=rows))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {}
    for code in "abm":
        report[code] = {}
        for mode in MODES:
            def value(c,h):
                return F(rows[c+str(h)]["arms"][mode]["score"])
            wins = []
            for h in range(2,21):
                row = rows[code+str(h)]
                if not value("b",h)>=value("a",h)>=value("m",h):
                    flags.append(["order",h,mode])
                if value(code,h)>F(row["without"]):
                    wins.append(h)
            if wins:
                h = min(wins)
                z = rows[code+str(h)]["arms"][mode]
                report[code][mode] = dict(first=h,live=float(F(z["score"])),
                    gain=float(F(z["gain"])),price=float(F(z["price"])),
                    used=float(F(z["spares"])),first_route=z["first"])
    return dict(flags=flags,tests=rows["tests"]["tests"],cases=len(PARTS),report=report)


if __name__=="__main__":
    submit("trialload",PARTS,["test_load.py","reset-plan.md"],evaluate,review)
