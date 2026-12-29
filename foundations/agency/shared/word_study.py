"""All uniform nonempty supports on four registers, plus repeated weights."""
from fractions import Fraction as F
from .batch import submit, tests
from .word import compare, shares

PARTS = [str(i) for i in range(32)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.shared.test_word")
    best = F(-1)
    count = different = 0
    for support in range(int(k)+1,1<<16,32):
        words = [i for i in range(16) if support >> i & 1]
        low,high,_ = compare(words)
        count += 1
        different += int(high!=low)
        if high-low > best:
            best, example = high-low, words
    return dict(flags=[], count=count, unequal=different, maximum=str(best), example=example)


def review(rows):
    n = sum(rows[k]["count"] for k in PARTS)
    top = rows[max(PARTS,key=lambda k:F(rows[k]["maximum"]))]
    controls = {"copies":[0,15], "parity":[0,3,5,6], "independent":list(range(16)),
                "display":[0,7], "sealed":[15]}
    return dict(flags=[] if n==65535 else ["incomplete"], tests=rows["tests"]["tests"],
                laws=n, orders=24*n, unequal=sum(rows[k]["unequal"] for k in PARTS),
                peak=top["maximum"], example=top["example"],
                controls={k:dict(entropy_shares=list(map(str,shares(words,4))),
                                 collision=str(compare(words)[2])) for k,words in controls.items()})


if __name__=="__main__":
    submit("jointword",PARTS,["word.py","test_word.py"],evaluate,review)
