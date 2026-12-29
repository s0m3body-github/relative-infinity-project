"""Compare limits and designs on a common scale, including the square-root window."""
from .batch import submit,tests
from .rate import screen

SIZES = (*range(1,33),40,48,56,64,80,96,112,127,128,192,255,256,384,511,512,768,
         1023,1024,1536,2048,3072,4096,6144,8192,12288,16384,24576,32768)
PARTS = list(map(str,range(len(SIZES))))


def evaluate(part):
    if part=="tests":
        return tests("foundations.agency.through.counting.test_rate")
    return screen(SIZES[int(part)])


def review(rows):
    a = [r for k in PARTS for r in rows[k]["rows"]]
    return dict(flags=[k for k in PARTS if rows[k]["flags"]],tests=rows["tests"]["tests"],
                cases=len(a),max_gap=max(r["error"] for r in a),
                primary=[[r["n"],r["necessary_bits"],r["ball_bits"],r["serial_bits"]]
                         for r in a if r["b"]*8==r["n"] and r["n"]&(r["n"]-1)==0],
                transition=[r for r in a if r["n"]==1024 and r["d"] in (2,8,32,128)])


if __name__=="__main__":
    submit("rate",PARTS,["rate.py","test_rate.py","window.py"],evaluate,review)
