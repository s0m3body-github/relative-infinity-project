"""Paired, zero-delay calibration and withheld delayed force readings."""
from statistics import mean
from .batch import submit,tests
from .gain import audit,observations,score

PARTS = [str(n) for n in range(32)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.feedback.test_gain")
    i = int(k)
    return score(i%8,1 if i%16<8 else -1,i//16)


def review(rows):
    workbook = audit(observations())
    flags = []
    if max(workbook["pop_error"],workbook["mean_error"])>1e-8:
        flags.append("cached")
    views = []
    for base in range(0,32,8):
        v = [rows[str(base+j)] for j in range(8)]
        if any(len(set(t["observations"][4]["errors"][:3]))!=1 for t in v):
            flags.append("alias")
        panel = [[mean(t["observations"][i]["inferred_cursor"][d] for t in v)
                  for i in range(5)] for d in (0,1)]
        views.append(dict(sign=v[0]["sign"],add=v[0]["add"],panel=panel,
                          means=[mean(t["loss"][k] for t in v) for k in range(4)],
                          paired=[sum(t["loss"][0]<t["loss"][k] for t in v)
                                  for k in (1,2,3)]))
    panel = [rows[str(i)]["observations"] for i in range(8)]
    return dict(flags=flags,tests=rows["tests"]["tests"],workbook=workbook,
                views=views,force_log=[mean(y["log_change"] for y in t[:4]) for t in panel],
                outside=[sum(t[j]["distance"]>1e-12 for t in panel) for j in range(5)],
                worst=[max(t[j]["distance"] for t in panel) for j in range(5)])


if __name__=="__main__":
    submit("loopgain",PARTS,["gain.py","test_gain.py","data.xml"],evaluate,review)
