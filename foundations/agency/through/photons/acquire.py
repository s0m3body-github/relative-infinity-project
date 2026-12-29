"""Pin public source bytes. No participant-level responses in the release."""
from hashlib import sha256
from pathlib import Path
from urllib.request import urlretrieve
from zipfile import ZipFile

URL = "https://ndownloader.figshare.com/files/46047231"
SOURCE = "ec0550417af2a3eb530ff5f892bdf1849fa01f629644b279c0e4fc70b83899d3"
BASE = Path("build/agency-photons")
RAW = BASE/"input/retina.zip"
PACK = BASE/"vision"
INDEX = Path(__file__).with_name("files.json")
MANIFEST = Path("rip_queue/datasets/agency-flashes.sha256")


def prepare():
    RAW.parent.mkdir(parents=True,exist_ok=True)
    if not RAW.exists():
        urlretrieve(URL,RAW)
    if sha256(RAW.read_bytes()).hexdigest()!=SOURCE:
        raise ValueError("input archive changed")
    import json
    PACK.mkdir(exist_ok=True)
    entries,content = {}, ""
    with ZipFile(RAW) as full:
        for path in sorted(full.namelist()):
            if path.startswith(("Psychophysics Data/","RGC Data/")) and path.endswith(".mat"):
                if ".." in Path(path).parts:
                    raise ValueError("invalid input member")
                item = full.read(path)
                pack = PACK / ("%03d.bin" % len(entries))
                pack.write_bytes(item)
                content += sha256(item).hexdigest()+"  "+str(pack)+"\n"
                entries[path] = pack.name
    index = json.dumps(entries,sort_keys=True,indent=2)+"\n"
    if INDEX.exists() and INDEX.read_text()!=index:
        raise ValueError("input listing changed")
    INDEX.write_text(index)
    if MANIFEST.exists() and MANIFEST.read_text()!=content:
        raise ValueError("retina subset changed")
    MANIFEST.write_text(content)


if __name__=="__main__":
    prepare()
