"""Check the signed 11-reading comparison directly against the individual study reductions."""
import json
from pathlib import Path
from statistics import mean
from math import isclose
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence, verdict
from rip_queue.data import sha
from . import review
from ... import two
from ..... import pump

ROOT=Path(__file__).parent
ORDER=(*two.BARS,"forward","sliding")
AXIAL="bare/surface/wave"
FULL="full/base/wave"
LOCAL="full/twelve/local"
WAVE="full/twelve/wave"


def check(run):
    p=Path("/parents")/(run["id"]+".json")
    obj=json.loads(p.read_bytes())
    r=obj["run"]
    if (r["id"]!=run["id"] or r["revision"]!=run["revision"] or r["recipe"]!=run["recipe"]
            or r["status"]!="completed" or not verified_steps(r,obj["receipts"])
            or set(r["after"])!=set(run["after"])):
        raise ValueError("unmatched evidence "+run["id"])
    return obj["files"]["comparison.json"]["data"],sha(p)


def reading(d,y):
    if d in two.BARS:
        x=two.point(d)
        obs,width=x["mean"],x["sigma"]
        pred=y["positions"][1][0]*.5
    else:
        obs,width=pump.READINGS[d]
        pred=sum((i+1)*v[0] for i,v in enumerate(y["positions"][:6]))/91.
    original=y["measurement"]
    delta=pred-obs
    z=delta/width
    if (not isclose(pred,original["predicted"],abs_tol=1.e-12)
            or not isclose(z,original["z"],abs_tol=1.e-12)
            or (abs(z)<=2)!=original["within_two"]):
        raise ValueError("exposure or width "+d)
    return dict(observed=obs,width=width,predicted=pred,z=z,upper=obs+2*width,
                above_window=delta-2*width,x=y["transverse"],excited=y["excited"][1],
                quarter_side=y["side"][:8])


def chart(series):
    # Three traces are vertically separated to keep coincident predictions visible.
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="798" viewBox="0 0 1060 798">',
         '<title>Signed discrepancies in the optical pump comparison</title>',
         '<rect width="1060" height="798" fill="#ffffff"/>',
         '<g font-family="DejaVu Sans, Arial, sans-serif" fill="#172f40">']
    def label(x,y,msg,size=14,anchor="start",bold=False,color="#172f40"):
        svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-weight="{700 if bold else 400}" font-size="{size}" fill="{color}">{msg}</text>')
    def line(x,y,xx,yy,col,width=1):
        svg.append(f'<path d="M{x} {y}L{xx} {yy}" stroke="{col}" stroke-width="{width}"/>')
    def axis(z):
        return 371+91*z
    colors=["#66798a","#036f7d","#ad4825"]
    label(38,42,"Where the diagonal drive changes the prediction",27,bold=True)
    label(39,70,"Signed error in units of the reported uncertainty. Shading marks the two-width window.",15)
    for i,(x,name) in enumerate(((45,"1D wave"),(220,"2D wave"),(400,"2D local return"))):
        svg.append(f'<circle cx="{x}" cy="101" r="5" fill="{colors[i]}"/>')
        label(x+12,106,name,14,bold=True,color=colors[i])
    svg.append(f'<rect x="{axis(-2)}" y="152" width="364" height="540" fill="#eaf5f3"/>')
    for tick in range(-2,5):
        x=axis(tick)
        line(x,152,x,692,"#649191" if tick==0 else "#ccdada",1.6 if tick==0 else 1)
        label(x,142,f"{tick:+d}" if tick else "0",13,"middle")
    label(39,142,"Setting",14,bold=True)
    for j,title in enumerate(["1D","Wave","Local"]):
        label(825+84*j,142,title,14,"end",True,colors[j])
    for i,d in enumerate(ORDER):
        center=177+48*i+(10 if i>=9 else 0)
        if i==9:
            line(38,center-30,1003,center-30,"#769195",1.6)
        name=d+" ms" if d in two.BARS else ("Forward" if d=="forward" else "Sliding")
        label(39,center+5,name,15,bold=d in ("5","15"))
        for j,key in enumerate((AXIAL,FULL,LOCAL)):
            z=series[key][d]["z"]
            y=center+(j-1)*11
            x=axis(z)
            line(axis(0),y,x,y,colors[j],1.7)
            svg.append(f'<circle cx="{x}" cy="{y}" r="4.3" fill="{colors[j]}"/>')
            label(825+84*j,center+5,f"{z:+.2f}",14,"end",abs(z)>2,colors[j])
    label(39,729,"Nine two-cycle readings and two 50 ms six-cycle slopes. The 15 ms point remains outside for both 2D solutions.",14)
    label(39,758,"Nakajima et al., Figs. 2 and 4a. Bulk current with a filled lowest band. Figure 4a values are digitized.",13,color="#475c69")
    return "\n".join(svg+["</g></svg>"])


def audit():
    rows,hashes=review.gather("all")
    joins=json.loads((ROOT/"joins.json").read_text())
    five=next(r for r in json.loads((ROOT/"interim.json").read_text()) if r["recipe"]=="diagonal-five")
    checked={}
    for run in joins+[five]:
        data,code=check(run)
        checked[run["id"]]=code
        if run==five:
            if len(data["inputs"])!=462 or set(data["inputs"])!=set(five["after"]):
                raise ValueError("missing five")
            if data["rows"]!={k:{"5":v["5"]} for k,v in rows.items() if "5" in v}:
                raise ValueError("interim versus final")
        else:
            if set(data["inputs"])!=set(run["after"]):
                raise ValueError("join inputs")
            for key,summary in data["results"].items():
                level,law=key.rsplit("/",1)
                for d,s in summary["scores"].items():
                    if s!=rows[level][d][law]["measurement"]:
                        raise ValueError("score mismatch")
            if run["recipe"]=="diagonal-review-all":
                final=data["results"]
    series={}
    stats={}
    for key,record in final.items():
        if not record["complete"]:
            continue
        level,law=key.rsplit("/",1)
        q={d:reading(d,rows[level][d][law]) for d in ORDER}
        series[key]=q
        def mae(skip):
            return mean(abs(v["z"]) for d,v in q.items() if d!=skip)
        missed=[d for d in ORDER if abs(q[d]["z"])>2]
        if set(missed)!=set(record["missed"]) or len(ORDER)-len(missed)!=record["hits"]:
            raise ValueError("coverage")
        stats[key]=dict(missed=missed,mean_abs_z=mae(None),excluding_five=mae("5"),
                        upper_excess_15=q["15"]["above_window"])
    diff={d:series[LOCAL][d]["predicted"]-series[WAVE][d]["predicted"] for d in ORDER}
    absolute={d:abs(series[AXIAL][d]["z"])-abs(series[FULL][d]["z"]) for d in ORDER}
    return dict(summary=stats,series=series,local_minus_matched=diff,absolute_z_reduction=absolute,
                max_matched_difference=max(map(abs,diff.values())),score_inputs=hashes,comparisons=checked)


if __name__=="__main__":
    report=audit()
    evidence("audit",report)
    evidence("chart",dict(svg=chart(report["series"])))
    verdict("diagnostic")
