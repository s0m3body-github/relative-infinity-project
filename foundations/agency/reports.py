"""Check separability of selected published points under reading uncertainty."""
from functools import lru_cache
import json
from pathlib import Path

HERE = Path(__file__).parent


def read():
    return json.loads((HERE/"reports.json").read_text())


def witness(no, yes, error, sign, *, closed=False):
    # Positive sign predicts experience at a higher score (a smaller row).
    # Opposite labels in forced reverse order require at least one error.
    @lru_cache(None)
    def visit(i, used):
        if i >= len(no):
            return []
        best = visit(i+1,used)
        for j,y in enumerate(yes):
            gap = sign*(y-no[i])-2*error
            if (used & (1<<j)) or gap < 0 or (gap == 0 and not closed):
                continue
            trial = [(i,j)] + visit(i+1, used|(1<<j))
            if len(trial)>len(best):
                best = trial
        return best
    return visit(0,0)


def best_case(no, yes, error, sign):
    # Independent optimization. Allow each dot to move in the direction
    # most favourable to the chosen threshold and test every endpoint gap.
    high = [sign*y+error for y in no]
    low = [sign*y-error for y in yes]
    return min(sum(2*y<t for y in high)+sum(2*y>=t for y in low)
               for t in range(2*min(high+low)-2, 2*max(high+low)+3))


def panel(name, error):
    p = read()["panels"][name]
    no = [j for i,j in p["no"]]
    yes = [j for i,j in p["yes_low"]+p["yes_high"]]
    comparisons = []
    for sign in (1,-1):
        pairs = witness(no,yes,error,sign,closed=True)
        strict = witness(no,yes,error,sign)
        lower = best_case(no,yes,error,sign)
        if lower!=len(pairs):
            raise ArithmeticError("Unresolved threshold bound")
        comparisons.append(dict(sign=sign, lower=lower, pairs=pairs, strict=strict))
    return dict(selected_no=len(no), selected_yes=len(yes), pixels=error,
                results=comparisons, minimum=min(t["lower"] for t in comparisons), flags=[])
