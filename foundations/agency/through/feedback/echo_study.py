"""Steady stimulation, fixed histories, label-free inversion and physical cuts."""
from .batch import submit,tests
from .echo import scan,analog,interruption

PARTS = [str(n) for n in range(39)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.feedback.test_echo",
                     "foundations.agency.through.photons.test_pixels")
    return scan(int(k)) if int(k)<32 else analog(int(k)-32)


def review(rows):
    words = sum(rows[k]["words"] for k in PARTS[:32])
    tail = [interruption(i) for i in range(64)]
    flags = [z["delay"] for z in tail if z["flags"]]
    return dict(flags=flags if words==1<<20 else ["coverage"],tests=rows["tests"]["tests"],
                delays=len(tail),tail=tail[19],
                histories=words,route=rows["32"]["trial"],fir=[rows[k] for k in PARTS[36:]])


if __name__=="__main__":
    submit("loopecho",PARTS,["target.md","echo.py","test_echo.py","../photons/test_pixels.py",
                             "../photons/pixels.py","../photons/instrument.py",
                             "../photons/Detector_bias_countrate.csv","echofirst.json"],evaluate,review)
