"""Join the original 125 receipts after repairing only JSON time-key handling."""
from pathlib import Path
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import transfer as t
from ..reflector import batch

if __name__=="__main__":
    packets, inputs = parents("observer-transfer-run")
    root = Path.cwd()
    original = t.HERE/"transfer-issued.txt"
    current = t.HERE/"transfer.py"
    if original.read_text().replace('observed[i]["snapshots"][t]', 'observed[i]["snapshots"][str(t)]') != current.read_text():
        raise ValueError("unexpected source change")
    src = {Path(p).resolve().relative_to(root).as_posix():sha(Path(p)) for p in
           [Path(batch.__file__),current,*t.FILES]}
    src[current.resolve().relative_to(root).as_posix()] = sha(original)
    rows = {}
    for params,data in packets:
        trial = data["reading.json"]
        if trial["sources"]!=src or trial["parameters"]!=params:
            raise ValueError("wrong inputs")
        rows[params["part"]] = trial["row"]
    if set(t.PARTS)!=rows.keys():
        raise ValueError("partial coverage")
    audit = t.review(rows)
    flags = {p:z["flags"] for p,z in rows.items() if z["flags"]}
    if audit["flags"]:
        flags["review"] = audit["flags"]
    src[current.resolve().relative_to(root).as_posix()] = sha(current)
    for p in (original,Path(__file__)):
        src[p.resolve().relative_to(root).as_posix()] = sha(p)
    evidence("summary",dict(sources=src,inputs=inputs,results=rows,audit=audit,flags=flags))
    verdict("gap" if flags else "diagnostic")
