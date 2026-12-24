"""Decompose each difficult reading before the longer transfer reductions."""
import sys
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import review, study


def decompose(drive):
    cells,hashes=parents("tube2-challenge")
    index={}
    for p,files in cells:
        q=files["cloud.json"]
        if p["level"]!="main" or p["drive"]!=drive or any(q[k]!=x for k,x in p.items()):
            raise ValueError("unmatched reading")
        index[p["law"],p["twist"],p["block"]]=q
    if len(index)!=48:
        raise ValueError("incomplete")
    twists=("-0.5","0.5")
    bulk=review.read(review.ROOT.parent/"audit.json")["data"]["series"]
    out={}
    for m in review.LAWS:
        items={(k,j):q for (law,k,j),q in index.items() if law==m}
        summary=study.combine(drive,"main",m,twists,items)
        base=bulk["full/twelve/"+m][drive]["predicted"]
        by={}
        for prep,v in summary["cases"].items():
            record=review.inspect(v,drive)
            obs=record["measured"]
            raw=record["raw"]["predicted"]
            results=[obs["predicted"],*v["alternatives"].values()]
            values=[study.measure(drive,y) for y in results]
            by[prep]=dict(record,bulk=base,finite_minus_bulk=raw-base,
                          upper_margin=obs["observed"]+2*obs["width"]-obs["predicted"],
                          detector_range=[min(results),max(results)],
                          all_inside=all(y["within_two"] for y in values),
                          changed_by_detector=len({y["within_two"] for y in values})>1)
        out[m]=dict(by=by,phase=summary["phase"],error=summary["error"],depth=summary["depth"])
    out["signed_camera_difference"]=out["local"]["by"]["equal"]["measured"]["predicted"]-out["wave"]["by"]["equal"]["measured"]["predicted"]
    return dict(inputs=hashes,drive=drive,report=out)


if __name__=="__main__":
    evidence("exposure",decompose(sys.argv[1]))
    verdict("diagnostic")
