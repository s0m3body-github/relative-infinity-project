"""Recreate minimal projections from the authors' OSF archives. Keep extracts local."""
import io
import hashlib
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

SOURCES = {
    "screen": ("ujna7", "e80bb3658a313961dcb24d436fea3c49fe145a6acbe08ba34d39d130343c07a3",
               "", 10, [2, 3, 8, 10]),
    "room": ("wbk5x", "b824315517d521bbfcc27663f56b4168e3ab1940e0281d8aa84e868a3f85bdb7",
             "", 14, [2, 3, 8, 10, 11, 12]),
    "colour": ("bcw9s", "c31b1e1e3292eefd07662ebe064e115ad660f0df6437bf13ec0ac6f9428bacc9",
               "Exp1_r1/DetectionsCB_exp1.csv", 11, [1, 2, 3, 4, 9, 11]),
    "faces": ("2yeqs", "f9dd4c0c6fe937fdeba8ceda9e26902735b87c00367f04bac33cac31d127d065",
              "Exp2_r1/DetectionsCB_exp2.csv", 8, [1, 2, 3, 4, 7, 8]),
}
ROOT = Path("build/ordered-reports")
PROJECTED = {
    "screen": "266b378beb3e06341d284c5ed3bd9956ea4ac97ad14b71fda27b4c2c883bc35d",
    "room": "06a386ef0f8617c8bfe96c180e3946a50cde5a76873db02d62e64901660097cd",
    "colour": "7b59098cd76b84442e20374f14fe9205562798380d3dee158bf8dc524296323a",
    "faces": "ef98d36428132b411470024f9358e4e0c24d04ead0b9e8eb7182faf6e99622ba",
}


def verify(name, buf):
    if hashlib.sha256(buf).hexdigest() != PROJECTED[name]:
        raise ValueError("projected data changed")
    return buf


def prepare(name, raw):
    _, digest, member, width, use = SOURCES[name]
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError("archive revision changed")
    if member:
        with ZipFile(io.BytesIO(raw)) as z:
            raw = z.read(member)
    out = []
    for line in raw.splitlines():
        # These pinned exports have no embedded commas. Preserve original quotes.
        fields = line.split(b",")
        if len(fields) != width:
            raise ValueError("data shape")
        out.append(b",".join(fields[k-1] for k in use))
    return verify(name, b"\n".join(out)+b"\n")


if __name__ == "__main__":
    ROOT.mkdir(parents=True, exist_ok=True)
    for name, (key, *_) in SOURCES.items():
        with urlopen(f"https://osf.io/download/{key}/", timeout=90) as f:
            (ROOT/(name+".csv")).write_bytes(prepare(name, f.read()))
