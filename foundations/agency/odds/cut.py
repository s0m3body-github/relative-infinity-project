"""Restrict one information cut. There is no observer access to the true regime."""
from fractions import Fraction as F
from .finance import M, ROUND, SCALE, scale, front, sum_front, gap, outcomes, scheduled

CODES = {"blank":(0,0,0), "negative":(0,0,1), "positive":(0,1,0),
         "presence":(0,1,1), "full":(0,1,2)}


def collapse(code):
    return [tuple(sum(row[k] for label,row in zip(code,M) if label == bit)
                  for k in (0,1)) for bit in sorted(set(code))]


def compare_cut(a,copy,trust):
    def fixed(plan):
        return scheduled(a,plan,1,copy,trust)
    blind = fixed((0,0))
    oracle = blind[0][0],blind[-1][1]
    one = front([*blind,*fixed((1,0)),*fixed((0,1))])
    after_skip = []
    after_buy = {k:[] for k in (*CODES,"pool","bit")}
    for first in (0,1):
        for state,r in outcomes(a,first):
            choices = [scheduled(state,(take,),1,copy,trust)
                       for take in range(1+int(state[0]>1))]
            free = front(pt for decision in choices for pt in decision)
            if not first:
                after_skip.append(scale(free,128*r,128*r))
                continue
            def informed(points,code):
                return sum_front(scale(points,x*r,y*r) for x,y in collapse(code))
            for name,code in CODES.items():
                after_buy[name].append(informed(free,code))
            # The same acquisition on all incoming symbols. Later action still uses the first.
            after_buy["pool"].append(front(pt for decision in choices
                                           for pt in informed(decision,CODES["full"])))
            # Pick a Boolean code on each accessible post-round reserve.
            after_buy["bit"].append(front(pt for name in CODES if name != "full"
                                          for pt in after_buy[name][-1]))
    fallback = sum_front(after_skip)
    scores = {k:gap(front([*fallback,*sum_front(pieces)]),oracle)
              for k,pieces in after_buy.items()}
    scores["one"] = gap(one,oracle)
    if not (scores["full"] <= scores["bit"] <= scores["negative"] <= scores["blank"]
            and scores["full"] <= scores["pool"] <= scores["one"]):
        raise ArithmeticError("access order")
    return {k:x/(SCALE*ROUND**2) for k,x in scores.items()}
