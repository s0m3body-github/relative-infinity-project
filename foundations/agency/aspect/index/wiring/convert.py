import csv,sys,json,hashlib
from collections import defaultdict
src,dst = sys.argv[1],sys.argv[2]
# After running, exchange source and target of worm.csv to make worm_turned.csv: the catalogue copy is transposed.
SETS = {"worm":("hermaphrodite_chemical",2,1),"ciona":("cintestinalis",2,None),"fly_larva":("fly_larva",2,4),
        "macaque47":("cocomac47",None,None),"macaque71":("young71",None,None)}
out = {}
for name,(folder,wcol,kind) in SETS.items():
    rows = [r for r in csv.reader(open(f"{src}/{folder}/edges.csv")) if r and not r[0].startswith("#")]
    nodes = [r for r in csv.reader(open(f"{src}/{folder}/nodes.csv")) if r and not r[0].startswith("#")]
    w = defaultdict(float)
    for r in rows:
        w[int(r[0]),int(r[1])] += float(r[wcol]) if wcol is not None else 1.
    w = {k:v for k,v in w.items() if k[0]!=k[1] and v>0}
    with open(f"{dst}/{name}.csv","w") as f:
        f.write("source,target,weight\n")
        for (a,b),v in sorted(w.items()):
            f.write(f"{a},{b},{v:g}\n")
    with open(f"{dst}/{name}_nodes.csv","w") as f:
        f.write("index,kind\n")
        for r in nodes:
            f.write(f"{int(r[0])},{(r[kind].strip() if kind is not None else '').replace(',',' ')}\n")
    out[name] = dict(nodes=len(nodes),links=len(w),rows_read=len(rows))
print(json.dumps(out,indent=1))
