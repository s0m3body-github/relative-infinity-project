"""Keep the agreement signal. Allow any two preinstalled actions instead of buy or wait."""
from fractions import Fraction as F
from .latch import Audit,COST,live


class TwoActions(Audit):
    def inspect(self,z,masks):
        base = super().inspect(z,masks)
        if not (base["zero"] and masks[0]==masks[-1] and masks[0] in "IO"):
            return base
        records = self.raw(masks)
        lawful = [a for a in COST if COST[a]<z[0]]
        # Entries are joint masses (no conditioning on a rare gate value).
        table = [{a:live(z,a)*sum((p*rate[a] for p,_,_,rate,w in records if w==same),F(0))
                  for a in lawful} for same in (True,False)]
        agree,disagree = (max(row,key=row.get) for row in table)
        score = table[0][agree]+table[1][disagree]
        if score==base["blind"]:
            return base
        b,full,zero,old,*_ = base["values"]
        if not b<=old<=score<=zero:
            raise ArithmeticError("menu inclusion")
        prob = base["opening"]
        def average(f):
            return prob*f(agree)+(1-prob)*f(disagree)
        cut = average(lambda a:table[0][a]+table[1][a])
        surv,spent = average(lambda a:live(z,a)),average(COST.get)
        if cut>b or spent!=sum(p*COST[agree if w else disagree] for p,_,_,_,w in records):
            raise ArithmeticError("resource control")
        return dict(zero=True,opening=prob,gain=score-b,pair=agree+disagree,
                    old=old,blind=b,last=full,table=table,
                    values=(b,full,zero,score,score,cut,surv,spent))
