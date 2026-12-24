"""Reduce the prespecified velocity panel without discarding failed trajectories."""
from collections import Counter
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict


def summarize(packet):
    rows = packet["rows"]
    valid = {k:v for k,v in rows.items() if "lost" not in v}
    stats = dict(trials=len(rows),read=len(valid),flags=len(packet["flags"]),
        energy=sum((v["drift"] or 0.)>.01 for v in valid.values()),
        max_charge=max(max(v["loss"]) for v in valid.values()),
        stopped=dict(Counter(v["marks"]["stop"] for v in valid.values())),
        full_laps=sum(v["end"]["lap"] is not None for v in valid.values()),
        opposite=sum(v["end"]["opposite"] is not None for v in valid.values()),
        radius=sum(v["end"]["event"]=="radius" for v in valid.values()),
        radar40=sum(v["marks"].get("radar40") is not None for v in valid.values()))
    summary,all_mesh={},{}
    for panel in packet["panels"]:
        pair,d,L,mode = panel.split("_")
        by_speed = {}
        for speed in (0,5,10,15,20,30,50,80):
            keys = [f"{pair}_{d}_{L}_{speed}_{mode}_{n}" for n in (8,16,32)]
            if not all(k in valid for k in keys):
                continue
            data = [rows[k] for k in keys]
            z = data[-1]
            ev = [v["end"]["event"] for v in data]
            count = [len(v["early"]["passages"]) for v in data]
            h = [v["marks"] for v in data]
            safe = all((v["drift"] or 0.)<=.01 and max(v["loss"])<=1.e-7 for v in data)
            readable = all(m.get("net") is not None for m in h)
            visible = [sum(t<=576 for t in m.get("passages",[])) for m in h]
            strict = readable and all(m.get("strict",False) for m in h)
            physical = all(v["early"]["last"]==576 and not v["early"]["images"] for v in data)
            if readable and min(visible)>=3:
                all_mesh[panel+"_"+str(speed)] = dict(safe=safe,physical=physical,strict=strict,
                    net=min(m["net"] for m in h)>0,counts=visible,matched=len(set(visible))==1)
            by_speed[str(speed)] = dict(classification=ev[0] if len(set(ev))==1 else ev,
                 safe=safe,charge_count=count,mark_count=visible,max_gap=z["end"]["maximum"],
                 turn=z["end"]["peak"],back=z["end"]["back"],radar=z["marks"].get("radar40"),
                 net=z["marks"].get("net"),clock=z["marks"]["last"],
                 cut=z["transport"]["until"],flux=z["transport"]["signed"],
                 balance=z["transport"]["balance"],kept=min(z["kept576"]))
        summary[panel]=by_speed
    stats.update(windows=len(all_mesh),strict=sum(v["strict"] for v in all_mesh.values()),
        safe_strict=sum(v["strict"] and v["safe"] and v["physical"] for v in all_mesh.values()),
        safe_net=sum(v["net"] and v["safe"] and v["physical"] for v in all_mesh.values()),
        matched_net=sum(v["net"] and v["safe"] and v["physical"] and v["matched"] for v in all_mesh.values()))
    return dict(stats=stats,panels=summary,windows=all_mesh)


if __name__=="__main__":
    packets,hashes = parents("recurring-cosmos-ring-escape-score")
    assert len(packets)==1
    parent = packets[0][1]["summary.json"]
    evidence("summary",dict(inputs=hashes,inherited=parent["flags"],**summarize(parent)))
    verdict("gap" if parent["flags"] else "diagnostic")
