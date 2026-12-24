"""Check the exact roster against each prior revision. Strip operational details."""
import base64
import gzip
import json
from pathlib import Path
import sys
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict

base = Path("repo/publication/drafts/hidden-phase-review")
spec = {
    "panel":("apertures",0,"trial","row","102260de8f0c39a2d1a815fe9a2c3284fbfed104"),
    "launch":("launch",1,"trial","result","789b4f40af7fd2c6ee679409aeb9d41341fedcd4"),
    "sensitive":("sensitive",0,"part","row","8c8545b4a740addabf2f14c220e7e08002abc4b1"),
}

if __name__=="__main__":
    series = sys.argv[1]
    family,stage,key,field,rev = spec[series]
    protocol = json.loads(Path(f"rip_queue/studies/recurring-{family}.json").read_bytes())
    recipe = protocol["stages"][stage]
    packets,ids = parents(recipe["recipe"])
    for f in Path("/parents").glob("*.json"):
        if json.loads(f.read_bytes())["run"]["revision"]!=rev:
            raise ValueError("revision")
    data = {}
    sources = packets[0][1]["reading.json"]["sources"]
    for name in ("compact_field.py","data/outgoing.json"):
        if sha(base/name)!=sources[name]:
            raise ValueError(name)
    if series=="launch" and sources!=json.loads((base/"data/launch-forecast.json").read_bytes())["sources"]:
        raise ValueError("forecast")
    for p,files in packets:
        packet = files["reading.json"]
        if packet["sources"]!=sources or packet["parameters"]!=p or p[key] in data:
            raise ValueError("trial")
        data[p[key]] = packet[field]
    if set(data)!=set(recipe["grid"][key]):
        raise ValueError("roster")
    body = json.dumps(data,allow_nan=False,sort_keys=True,separators=(",",":")).encode()
    archive = gzip.compress(body,mtime=0)
    if json.loads(gzip.decompress(archive))!=data:
        raise ValueError("round trip")
    evidence("archive",dict(encoded=base64.b64encode(archive).decode()))
    evidence("summary",dict(series=series,inputs=ids,sources=sources,count=len(data),bytes=len(archive)))
    verdict("pass")
