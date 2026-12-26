"""Check linear-response estimates, bootstrap controls and the new curvature test."""
from contextlib import redirect_stdout
import csv
from io import StringIO
from math import log, sqrt
from pathlib import Path
import runpy
import sys
import tempfile
import traceback

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import continuum as c, response as r

HERE = Path(__file__).parent
REFERENCE = HERE/"reference"
CHECKER = REFERENCE/"RI_stress_check.py"
GRID = REFERENCE/"RI_stress_grid.csv"
FILES = [CHECKER, GRID, REFERENCE/"RI_stress_note.pdf", *(HERE/f for f in (
    "test_stress.py","protocol.md","forecast-push.json","continuum.py","response.py","rule.py"))]
FILES.extend(HERE.parent/f for f in ("model.py","precision.py","stability.py","transfer.py",
                                    "test_transport.py","test_stability.py","test_transfer.py"))
ROOT = 2.59951690178
QS = (0.,.2,.5,1.,2.,2.5,ROOT,2.65,3.)
INV = (4,8,16,32,64)
PARTS = ["tests","reference","stress","roots","prior",
         *(f"zone-{i}" for i in INV),*(f"weak-{i}" for i in (3,5,7,9))]


def grid(path):
    with path.open(newline="") as src:
        rows = [{key:float(v) for key,v in row.items()} for row in csv.DictReader(src)]
    if [(row["inv_pitch"],round(row["Q"],10)) for row in rows] != [
            (inv,round(q,10)) for inv in INV for q in QS]:
        raise ValueError("unexpected grid")
    return rows


def replay():
    output,args = StringIO(),sys.argv
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/"repeat.csv"
        try:
            sys.argv = [str(CHECKER),"--csv",str(path)]
            with redirect_stdout(output):
                runpy.run_path(str(CHECKER), run_name="__main__")
        except Exception:
            return dict(lines=output.getvalue().splitlines(),flags=[traceback.format_exc()])
        finally:
            sys.argv = args
        issued,repeat = grid(GRID),grid(path)
        errors = {k:max(abs(a[k]-b[k]) for a,b in zip(issued,repeat,strict=True)) for k in issued[0]}
        return dict(lines=output.getvalue().splitlines(),changes=errors,
                    flags=[k for k,v in errors.items() if not v < 1e-9])


def stress():
    rows = [c.reading(q) for q in QS]
    flags = []
    for z in rows:
        if (abs(z["free11"]+.07016978997) >= 1e-9 or abs(z["free11"]) <= .06
                or z["tensor_error"] >= 1e-9 or z["positive"] <= 0):
            flags.append(str(z["Q"]))
    if max(abs(rows[0][k]-1) for k in ("minimal","half","electric")) >= 1e-9:
        flags.append("normalization")
    root = c.zero()
    if not (abs(root-ROOT)<2e-9 and rows[5]["minimal"]>0>rows[7]["minimal"]
            and abs(rows[6]["half"]-.08653590)<1e-7 and abs(rows[6]["electric"]-.00697697)<1e-7):
        flags.append("signed responses")
    return dict(rows=rows,root=root,coarse=c.zero(order=24),flags=flags)


def roots():
    low,high = [c.crossings(n) for n in (24,40)]
    err = max(abs(log(a/b)) for a,b in zip(low,high,strict=True))
    signs = [c.numerator(q,1/32) for q in (0.,3.,2.**100)]
    ok = signs[0]>0>signs[1] and signs[2]>0 and err<1e-5 and high[0]<3<high[1]
    return dict(low=low,high=high,log_error=err,signs=signs,flags=[] if ok else ["roots"])


def zone(inv):
    low,high = [r.Zone(1/inv,n) for n in (16,28)]
    rows = [row for row in grid(GRID) if row["inv_pitch"]==inv]
    readings,flags = [],[]
    for row in rows:
        q = row["Q"]
        first,actual = low.probe(q),high.probe(q)
        errors = {k:actual[k]-row[k] for k in ("bare","matched","pole_E2","norm","rest_inverse_coupling")}
        errors["continuum"] = c.reading(q)["minimal"]-row["continuum"]
        change = max(abs(first[k]-v) for k,v in actual.items())
        readings.append(dict(Q=q,results=actual,errors=errors,change=change))
        if max(change,*map(abs,errors.values())) >= 1e-8:
            flags.append(str(q))
    roots = {kind:high.root(kind) for kind in ("bare","matched")}
    root_error = max(abs(v-rows[0][k+"_root"]) for k,v in roots.items())
    clocks = [r.uniform(1/inv,p) for p in (0.,1.)]
    if root_error >= 2e-8 or high.bound() <= .4:
        flags.append("root or stability")
    if any(z["pole_error"]>=1e-7 or z["clock_error"]>=1e-5 for z in clocks):
        flags.append("uniform")
    return dict(readings=readings,roots=roots,root_error=root_error,C=r.cutoff(),clocks=clocks,
                bound=high.bound(),flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_stress")
    if part=="prior":
        return tests(*(__package__.rsplit(".",1)[0]+".test_"+s
                       for s in ("transport","stability","transfer")))
    if part.startswith("zone-"):
        return zone(int(part.split("-")[1]))
    if part.startswith("weak-"):
        binding = 10.**(-int(part.split("-")[1]))
        low,high = [c.zero(binding,n) for n in (24,40)]
        return dict(binding=binding,low=low,high=high,error=high-sqrt(6.5),
                    flags=[] if abs(low-high)<1e-7 else ["refinement"])
    return {"reference":replay,"stress":stress,"roots":roots}[part]()


def review(rows):
    flags = []
    zones = [rows[f"zone-{i}"] for i in INV]
    if abs(rows["weak-9"]["error"])>=min(.002,abs(rows["weak-3"]["error"])):
        flags.append("weak binding")
    q = rows["stress"]["root"]
    slopes = {k:(v-q)*64**2 for k,v in zones[-1]["roots"].items()}
    if abs(slopes["bare"]/.00213315-1)>=.01 or abs(slopes["matched"]/slopes["bare"])>=.01:
        flags.append("leading pitch term")
    shifts = [abs(v) for z in zones for row in z["readings"] for v in row["errors"].values()]
    return dict(flags=flags,points=sum(len(z["readings"]) for z in zones),
                largest_difference=max(shifts),min_bound=min(z["bound"] for z in zones),slopes=slopes,
                residual=max(z["tensor_error"] for z in rows["stress"]["rows"]),
                clock=max(row["clock_error"] for z in zones for row in z["clocks"]))


if __name__=="__main__":
    run("emitter-stress",PARTS,FILES,evaluate,review)
