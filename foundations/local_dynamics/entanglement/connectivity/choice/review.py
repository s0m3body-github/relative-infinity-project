"""Compare transfer and outcome consistency on matched controls without selecting per reading."""
import json
from pathlib import Path
from rip_queue.study_inputs import plans,load
from rip_queue.science import evidence,verdict

ROOT=Path(__file__).parent


def review():
    pilots=json.loads((ROOT/"pilots.json").read_text())
    spec=plans(ROOT,["choice-kernel","choice-order","choice-fraction"],pilots)
    packets,hashes=load(spec)
    def score(name):
        key,=(j for j,s in spec.items() if s["recipe"]=="choice-"+name+"-score")
        return packets[key]["summary.json"]
    kernel=score("kernel")
    order=score("order")["results"]
    fractions=score("fraction")["results"]
    diagnostics={}
    for dm,group in order.items():
        worst={}
        for tag,item in group["rows"].items():
            b,n=tag.split("/")
            ref=kernel["results"][dm+"/"+b]["kernel"][n]
            if abs(item["target"]-ref)>1.e-10:
                raise ArithmeticError("Angle convention mismatch")
            for k,expected in (("send_a",ref),("send_b",ref),("order_delta",0.),
                               ("a_sender",0.),("b_sender",0.),("a_receiver",0.),("b_receiver",0.)):
                mean,se=item[k]
                delta=mean-expected
                if k not in worst or abs(delta)>abs(worst[k]["delta"]):
                    worst[k]=dict(tag=tag,delta=delta,se=se)
        if abs(group["local_chsh"][0])>2:
            raise ValueError("Local control")
        diagnostics[dm]=dict(worst=worst,local_chsh=group["local_chsh"],
                             chsh=group["rows"]["0/2"],chain14=group["rows"]["0/14"])
    fits={}
    for tag,row in fractions.items():
        fits[tag]=dict(q=row["q"],range_at_cut=row["range_at_cut"],tail=row["tail"],se=row["se"],
            delta_chi2=row["improvement"],local_cost=row["local_cost"],draws=row["draws"],
            transfer={source:{rule:r[rule]["hold_rms"] for rule in ("reference","mixture","local","always")}
                      for source,r in row["series"].items()})
    return dict(inputs=hashes,control=kernel["control"],planar=kernel["planar"],
                deterministic=kernel["results"],events=diagnostics,fits=fits,
                spherical_order=order["3/2"],spherical_fits={k:v for k,v in fractions.items() if k.startswith("3/2/")})


if __name__=="__main__":
    evidence("comparison",review())
    verdict("diagnostic")
