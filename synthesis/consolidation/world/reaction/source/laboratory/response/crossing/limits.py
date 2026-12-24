"""Distinct limiting controls and timing checks for a finite distribution."""
import json
from . import common as c, cloud

PARTS = ["phase"]


def run(k):
    # The original phase dispatch fell through to a geometry parser.
    assert k=="phase"
    return c.d.closer.run("baseline")


def compare(rows):
    old = json.loads((c.HERE/"control_receipts.json").read_text())
    assert len(old)==12 and not set(old).intersection(rows)
    assert all(v["revision"]=="e5c1e49fefe74e38ac683074ae0adfd90530a75f" and
               len(v["sha256"])==64 and v["row"].get("ok",True) for v in old.values())
    rows.update({k:v["row"] for k,v in old.items()})
    delta = {m:float(max(abs(c.np.array(rows[m]["phase"])-c.combined(c.phases(m)))))
             for m in c.d.MODES}
    return dict(data=rows,absolute=delta,flags=[m for m,x in delta.items() if x>1.e-7])


if __name__=="__main__":
    c.dispatch("world-crosscheck",PARTS,(*cloud.FILES,"limits.py","control_receipts.json"),run,compare)
