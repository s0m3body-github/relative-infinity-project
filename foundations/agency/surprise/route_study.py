"""The apparatus that writes a bit and one that selects which bit survives."""
from fractions import Fraction as F
from itertools import product

from . import relay as lab
from .batch import submit,tests

RATES = sorted({F(j,32) for j in range(33)} | {F(j,196) for j in
                (74,75,76,82,83,84,90,91,92)})
MASKS = list(product((F(0),F(1,2),F(7,8),F(1)),(F(j,8) for j in range(9))))
PARTS = [f"r{i}" for i in range(len(RATES))]+[f"m{i}" for i in range(len(MASKS))]


def disturb(q,p):
    sham,perturbed = [lab.history(kind,p,q=q) for kind in (False,True)]
    same,changed = lab.accuracy(sham),lab.accuracy(perturbed)
    flags = []
    if (same,changed)!=((1+q)/2,(1+q*(1-2*p))/2):
        flags.append("accuracy")
    if lab.history(False,q=q)!=lab.history(True,q=q) or lab.history(False,q=q)!=sham:
        flags.append("ordinary")
    if any(sum(lab.retained(law).values())!=lab.HALF for law in (sham,perturbed)):
        flags.append("survival")
    distances = [lab.distance(lab.history(False,q=q,**kw),lab.history(True,q=q,**kw))
                 for kw in (dict(reveal=True),dict(seed=F(5,8)))]
    if distances!=[q/2,q/8]:
        flags.append("seed")
    values = [lab.deliver(perturbed,F(1),invert=rev)["send"] for rev in (0,1)]
    return dict(flags=flags,q=str(q),p=str(p),select=str(same),write=str(changed),
                visible=str(distances[0]),bias=str(distances[1]),read=str(max(values)),
                tv=str(lab.distance(sham,perturbed)))


def transfer(b):
    flags = []
    source = lab.history(True)
    scores = lab.deliver(source,b)
    if scores != lab.deliver(lab.history(False),b):
        flags.append("origin")
    if scores["own"]!=F(339,1024) or scores["send"]!=(1+b*F(49,64))/4:
        flags.append("precommit")
    rekey = lab.deliver(source,b,rekey=True)
    if rekey["send"]!=F(1,4):
        flags.append("new wiring")
    gain = scores["by_hit"]-max(scores["own"],scores["send"])
    if (gain>0)!=(F(75,196)<b<F(13,28)) or max(scores.values())!=max(
            scores["by_hit"],scores["own"],scores["send"]):
        flags.append("timing")
    flag,leak = [lab.route_accuracy(source,i) for i in (1,2)]
    if flag!=F(1,2) or leak!=F(15,16):
        flags.append("address")
    # Extra flag charged as independent delivery loss on the adaptive route.
    max_loss = max(0,gain/scores["by_hit"])
    return dict(flags=flags,b=str(b),scores={k:str(v) for k,v in scores.items()},
                rekey=str(rekey["send"]),flag=str(flag),leak=str(leak),gain=str(gain),
                gain_conditional=float(2*gain),max_loss=str(max_loss))


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_route")
    i = int(part[1:])
    return transfer(RATES[i]) if part[0]=="r" else disturb(*MASKS[i])


def review(rows):
    return dict(flags=[k for k in PARTS if rows[k]["flags"]],tests=rows["tests"]["tests"],
                masks=len(MASKS),copies=len(RATES),
                tie=rows["r"+str(RATES.index(F(83,196)))],
                masking=rows["m"+str(MASKS.index((F(7,8),F(1,2))))])


if __name__=="__main__":
    submit("relay",PARTS,["relay.py","test_route.py"],evaluate,review)
