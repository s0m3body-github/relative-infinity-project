"""Pull back the full 90-site readout and deliver late corrections to a moving target."""
from . import pair_study as parent, route as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-sideband"
FILES = [*parent.FILES,parent.__file__,D/"route.py",D/"test_route.py",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*[f"h{i}" for i in range(90)],*[f"t{i}" for i in range(84)]]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_route")
    i = int(part[1:])
    if part[0]=="h":
        return lab.hardware(i)
    j,k = divmod(i,2)
    if j<16:
        h,d = divmod(j,4)
        l = (0.,.5,(15/16)**4,1.)[d]
        return lab.run(h+1,k,l,1.,0.)
    if j<26:
        return lab.run(1,k,0.,1.,(0.,.0001,.0005,.001,.002,.003,.005,.01,.05,.5)[j-16])
    if j<38:
        return lab.run(1,k,0.,1.,0.,(1,10,20,30,40,42,43,44,50,80,100,200)[j-26])
    return lab.run(1,k,.5,1.,0.,speed=1.8 if j>=40 else 1.,broken=j%2==1)


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    cells = [rows[f"t{i}"] for i in range(84)]
    assert all(rows[f"h{i}"]["masks"]==rows["h8"]["masks"] for i in range(8,90))
    return dict(flags=flags,tests=rows["tests"]["tests"],first=cells[:2],
                worst=max(y.get("error",0) for y in rows.values()),
                deadlines=[[a["hop"],a["times"],a["motion"]] for a in cells[:32:8]+cells[1:32:8]],
                damage=[[a["flip"],a["motion"]] for a in cells[33:52:2]])


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
