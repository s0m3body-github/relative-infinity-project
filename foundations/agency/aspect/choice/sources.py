"""Download only on explicit request. Preserve the OSF digests and drop demographics."""
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen
import sys

FILES = {
    "first": ("zc3bj", 24, "c62aca3bb48c0bb33a50b944b3e8f59947ff491a77158299c9f926b793238d7c",
              "6370ad0473331b6b9285b1bd1dbc541dcc901f0308394001567d9a016859fc69"),
    "second": ("ra24p", 35, "f8bb70e132052b9a96a89eca35fa6145809a61a93cb738b91b2c5537898bcd5c",
               "1923ad4a55aeddc55bdc12efe673db67e2becb8e150d71d94b813de9179a81bf"),
}
CACHE = Path("build/choice-blindness")


def verify(buf, digest):
    if sha256(buf).hexdigest() != digest:
        raise ValueError("archive changed")
    return buf


def project(buf, key):
    _, last, original, reduced = FILES[key]
    rows = verify(buf, original).replace(b"\r\n", b"\n").splitlines(keepends=True)
    cols = (1, 4, 5, 6, 7, 8, 9, 11, last)
    out = bytearray()
    for row in rows:
        fields = row.rstrip(b"\n").split(b"\t")
        out += b"\t".join(fields[c-1] for c in cols)+b"\n"
    return verify(bytes(out), reduced)


def source(key):
    for base in (Path(__file__).parent/"input", CACHE):
        path = base/(key+".tsv")
        if path.exists():
            return verify(path.read_bytes(), FILES[key][-1]).decode("utf-8")
    raise FileNotFoundError("Run python3 -m foundations.agency.aspect.choice.sources first")


if __name__ == "__main__":
    CACHE.mkdir(parents=True, exist_ok=True)
    for name, (identifier, *_) in FILES.items():
        if sys.argv[1:]:
            data = (Path(sys.argv[1])/(identifier+".txt")).read_bytes()
        else:
            with urlopen(f"https://osf.io/download/{identifier}/", timeout=60) as reply:
                data = reply.read()
        (CACHE/(name+".tsv")).write_bytes(project(data, name))
