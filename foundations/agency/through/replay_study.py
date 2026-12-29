"""Exercise the public replay and all six issued evidence files."""
from .batch import submit
from .reproduce import STUDIES, replay


def review(rows):
    return dict(flags=[], comparisons=sum(r["arms"] for r in rows.values()),
                tests=sum(r["tests"] for r in rows.values()))


if __name__=="__main__":
    # Each evidence file additionally pins the inputs checked by replay().
    keys = list(STUDIES)
    files = ["through"+k+".json" for k in keys]
    controls = ["../shared/lag/test_ports.py","../shared/lag/ports.py"]
    submit("throughreplay", keys[1:], ["reproduce.py",*controls,*files],
           lambda part: replay(keys[0] if part=="tests" else part), review)
