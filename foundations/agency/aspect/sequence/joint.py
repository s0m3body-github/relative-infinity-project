"""Condition on one neighbour score to test the other. Check the original margins."""
from collections import Counter
from math import sqrt
import json

from . import carry as c
from .sources import verify

MODES = ("halves", "interleaved", "halves-wide", "interleaved-wide")
PARTS = [s+"-joint-"+m for s in c.SAMPLES for m in MODES]


def describe(law, obs):
    n = sum(law.values())
    x, y = [sum(k[j]*w for k, w in law.items()) for j in (0, 1)]
    xx, yy = [n*sum(k[j]**2*w for k, w in law.items())-s*s for j, s in enumerate((x, y))]
    xy = n*sum(i*j*w for (i, j), w in law.items())-x*y
    result = {"correlation": xy/sqrt(xx*yy) if xx*yy else None}
    for t, name in enumerate(("previous", "next")):
        hist, cut = Counter(), Counter()
        for k, w in law.items():
            hist[k[t]] += w
            if k[1-t] == obs[1-t]:
                cut[k[t]] += w
        result[name] = c.summarize(hist, obs[t])
        result["given_"+("next" if t == 0 else "previous")] = c.summarize(cut, obs[t])
    return result


def read(key, root=c.ROOT):
    verify(key.split("-")[0], (root/(key.split("-")[0]+".csv")).read_bytes())
    law, obs = c.run(key, root)
    return dict(observed=obs, law={str(i): str(n) for i, n in sorted(law.items())})


def review(rows):
    out = {}
    for mode in MODES:
        items = [rows[k+"-joint-"+mode] for k in c.SAMPLES]
        law = c.convolve([Counter({int(k): int(v) for k, v in e["law"].items()}) for e in items])
        packed = {divmod(z, c.BASE): n for z, n in law.items()}
        obs = divmod(sum(e["observed"] for e in items), c.BASE)
        out[mode] = describe(packed, obs)
    return out


if __name__ == "__main__":
    print(json.dumps(review({k: read(k) for k in PARTS}), indent=2))
