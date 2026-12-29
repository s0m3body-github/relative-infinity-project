"""Download only the source tables and BIDS event files needed for the comparison."""

from hashlib import sha256
import json
from pathlib import Path
import sys
import time
from urllib.request import urlopen
from zipfile import ZipFile

from . import data, events, trials


def fetch(url, target):
    if target.exists():
        return
    for attempt in range(3):
        try:
            with urlopen(url, timeout=60) as response:
                raw = response.read()
            target.write_bytes(raw)
            return
        except OSError:
            if attempt == 2:
                raise
            time.sleep(2**attempt)


def prepare(root):
    root.mkdir(exist_ok=True, parents=True)
    spec = json.loads((data.HERE / "sources.json").read_text())
    source = spec["MEG"]
    fetch(source["download"], root / source["save_as"])
    earlier = spec["earlier"]
    files = [n for n in data.FILES.values() if n != source["save_as"]]
    if not all((root / n).exists() for n in files):
        path = root / "original.zip"
        fetch(earlier["download"], path)
        if sha256(path.read_bytes()).hexdigest() != earlier["sha256"]:
            raise ValueError("unexpected behavioral archive")
        with ZipFile(path) as z:
            for n in files:
                (root / n).write_bytes(z.read(earlier["path"] + n))
    for k in data.FILES:
        data.read(root, k)
    spec = spec["events"]
    rev = spec["revision"]
    tree = root / "tree.json"
    fetch(
        "https://api.github.com/repos/OpenNeuroDatasets/ds006720/git/trees/"
        + rev
        + "?recursive=1",
        tree,
    )
    info = json.loads(tree.read_text())
    if info["sha"] != rev or info["truncated"]:
        raise ValueError("incomplete event index")
    for item in info["tree"]:
        path = item["path"]
        if Path(path).match(spec["paths"]):
            fetch(spec["base"] + rev + "/" + path, root / Path(path).name)
    digest, runs = events.markers(root)
    if digest != trials.EVENT_HASH or len(runs) != 184:
        raise ValueError("unexpected event files")
    print("Verified four tables and 184 event files.")


if __name__ == "__main__":
    prepare(Path(sys.argv[1]))
