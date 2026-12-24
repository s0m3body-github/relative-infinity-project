"""Cross-check the archived decisions without rerunning the stellar or transport models."""
from collections import Counter
from rip_queue.study_inputs import load
from rip_queue.science import evidence, verdict

STRUCTURE = "5b0aebf7d869428b9b7e45f7ee558588"
COMPARISON = "2c733faf472241d68c563b59c78425ab"
JOINT = "bd447e72544c4508b2d316306e72b9e1"
REV = "d03dc00317a56d454d52d8c38b44af2547b6ddb0"
CAPS = ("weak","wider","broad")


def decision(row,cap):
    values = [q[cap] for q in row["measurements"]]
    if len(values)!=3 or set(values)-{"inside","straddles","outside"}:
        raise ValueError("unscored timing control")
    if "outside" in values:
        return "outside"
    return "straddles" if "straddles" in values else "inside"


def main():
    packets, hashes = load({
        STRUCTURE:dict(recipe="support-structure",revision=REV,parameters={}),
        COMPARISON:dict(recipe="support-review",revision=REV,parameters={}),
        JOINT:dict(recipe="support-joint",revision="7b239746851cba028dbc2885ec7de0b48867892c",parameters={})
    })
    fluid = packets[STRUCTURE]["structure.json"]
    sky = packets[COMPARISON]["comparison.json"]
    joined = packets[JOINT]["shared-law.json"]
    grid = joined["grid"]
    if (len(grid)!=15 or set(grid)!=set(fluid["stars"]) or set(grid)!=set(sky["laws"])
            or fluid["campaigns"]!=sky["timing"] or joined["flags"]
            or sky["inputs"][STRUCTURE]!=hashes[STRUCTURE]
            or joined["inputs"][COMPARISON]!=hashes[COMPARISON]):
        raise ValueError("check lineage, numerical flags or timing controls")
    trials, laws, matching = {}, {}, {}
    for key,body in grid.items():
        valid = []
        unresolved = 0
        for gas,rows in fluid["stars"][key].items():
            eligible = [r for r in rows if r["spin_possible"] and r["resolved"]]
            unresolved += sum(not r["resolved"] for r in rows)
            before = body["not_excluded_or_dwarf_ambiguous"][gas]
            if len(eligible)!=before["eligible"]:
                raise ValueError("spin screen mismatch")
            for cap in CAPS:
                if sorted(r["depth"] for r in eligible if decision(r,cap)!="outside")!=before[cap]:
                    raise ValueError("different stellar inputs in the three timing reductions")
            valid += eligible
            if key in ("once64","every64"):
                matching.setdefault(key,{}).update({(gas,r["depth"]):r for r in eligible})
        times = {cap:dict(Counter(decision(r,cap) for r in valid)) for cap in CAPS}
        ppms = [r["signed_ppm"] for r in valid]
        image = body["nominal_images"]
        if set(image)!={"Keck","VLTI"}:
            raise ValueError("expected both calibrations")
        laws[key] = dict(eligible=len(valid),unresolved=unresolved,decisions=times,
            ppm=[min(ppms),max(ppms)],max_solver_change_ppm=max(r["method_change_ppm"] for r in valid),
            nominal=image,shadow_percent=100*body["image_delta"],
            image_variants_inside=sky["laws"][key]["variants_inside"],s2=body["stellar_tails"])
        for name,signal in body["signal"].items():
            mode = name.split("/")[-1]
            trials.setdefault(mode,Counter())[signal["diagnosis"]]+=1
    if sum(sum(c.values()) for c in trials.values())!=192:
        raise ValueError("incomplete transport controls")
    pairs = matching["once64"].keys() & matching["every64"].keys()
    def summary(cap):
        return dict(same_inputs=len(pairs),pairs=dict(Counter(
            "/".join(decision(matching[k][i],cap) for k in ("once64","every64")) for i in pairs)))
    common = {cap:{choice:[k for k,v in laws.items() if all(v["nominal"].values())
                            and v["decisions"][cap].get(choice,0)>0]
                   for choice in ("inside","straddles")} for cap in CAPS}
    evidence("conclusion",dict(inputs=hashes,campaigns=fluid["campaigns"],laws=laws,
             transport=trials,both_images_and_timing=common,
             once64_then_every64={cap:summary(cap) for cap in CAPS}))
    verdict("diagnostic")


if __name__=="__main__":
    main()
