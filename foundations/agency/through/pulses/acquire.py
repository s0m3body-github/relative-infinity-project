"""Recreate minimal data packs from public NEMAR source files by content hash."""
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from hashlib import sha256
from pathlib import Path
import json
import re
import time
from urllib.request import Request, urlopen

REVISION = "5ddef986eb3d52b5351daa9237e95ca2605ecb1c"
PROJECT = "nemarDatasets/nm001100"
RAW = f"https://raw.githubusercontent.com/{PROJECT}/{REVISION}/"
ARCHIVE = "https://nemar.s3.us-east-2.amazonaws.com/nm001100/objects/"
PATH = Path("build/agency-pulses/n2")
INDEX = Path(__file__).with_name("windows.json")
DATASET = Path("rip_queue/datasets/agency-n2.sha256")
LEADS = ("36","224","87","153")
STARTS = (35,95)


def download(url, window=None):
    for attempt in range(5):
        try:
            request = Request(url, headers={"User-Agent":"RI-open-EEG-reproduction/1"})
            if window is not None:
                first, stop, total = window
                request.add_header("Range",f"bytes={first}-{stop-1}")
            with urlopen(request, timeout=100) as response:
                if window is not None:
                    if response.headers.get("Content-Range")!=f"bytes {first}-{stop-1}/{total}":
                        raise ValueError("archive object size or range changed")
                content = response.read()
                if window is not None and len(content)!=stop-first:
                    raise OSError("incomplete range")
                return content
        except OSError:
            if attempt==4:
                raise
            time.sleep(2**attempt)


def digest(data):
    return sha256(data).hexdigest()


def subset(url, total):
    """Select whole one-second EDF records. Keep the original scaling fields."""
    data = download(url,(0,66048,total))
    n = int(data[252:256])
    offset = int(data[184:192])
    if (offset!=256+256*n or int(data[236:244])<115 or float(data[244:252])!=1
            or data[:8].strip()!=b"0"):
        raise ValueError("unexpected EDF framing")
    fields = []
    pos = 256
    for width in (16,80,8,8,8,8,8,80,8,32):
        cols = [data[i:i+width].strip() for i in range(pos,pos+n*width,width)]
        fields.append(cols)
        pos += n*width
    sizes = [2*int(v) for v in fields[8]]
    stride = sum(sizes)
    if offset>len(data) or total!=offset+stride*int(data[236:244]):
        raise ValueError("EDF length")
    segments = [download(url,(offset+s*stride,offset+(s+20)*stride,total)) for s in STARTS]
    parts, scales = [], []
    for label in LEADS:
        i = fields[0].index(label.encode())
        if sizes[i]!=1000 or fields[2][i]!=b"uV" or fields[0].count(label.encode())!=1:
            raise ValueError("lead format")
        scales.append([fields[j][i].decode() for j in (3,4,5,6)])
        for segment in segments:
            for t in range(20):
                index = stride*t+sum(sizes[:i])
                parts.append(segment[index:index+1000])
    return scales, b"".join(parts)


def pack(path):
    base = path.removesuffix("_eeg.edf")
    who, run = re.search(r"sub-(\d+)_task-sleep_run-(\d+)", base).groups()
    key = who+"-"+run
    dest = PATH/(key+".bin")
    if not dest.exists():
        name = download(RAW+path).decode().strip().split("/")[-1]
        pattern = re.fullmatch(r"SHA256E-s(\d+)--([a-f0-9]{64})\.edf",name)
        if not pattern:
            raise ValueError("unexpected archive object")
        event = download(RAW+base+"_events.tsv")
        row, = csv.DictReader(event.decode("utf-8-sig").splitlines(), delimiter="\t")
        scales, cols = subset(ARCHIVE+name, int(pattern[1]))
        header = dict(labels=LEADS, scales=scales, edf=pattern[2], event=digest(event),
                      category=row["experience_category"], epoch=row["last_sleep_stage"])
        tmp = dest.with_suffix(".tmp")
        tmp.write_bytes(json.dumps(header,sort_keys=True).encode()+b"\n"+cols)
        tmp.replace(dest)
    content = dest.read_bytes()
    hdr, samples = content.split(b"\n",1)
    if len(samples)!=160000:
        raise ValueError("short window")
    meta = json.loads(hdr)
    return key, dict(path=path, edf=meta["edf"], event=meta["event"], pack=digest(content))


def prepare():
    PATH.mkdir(parents=True,exist_ok=True)
    if INDEX.exists():
        paths = [z["path"] for z in json.loads(INDEX.read_text()).values()]
    else:
        tree = json.loads(download(f"https://api.github.com/repos/{PROJECT}/git/trees/{REVISION}?recursive=1"))
        if tree["truncated"]:
            raise ValueError("incomplete Git tree")
        paths = [z["path"] for z in tree["tree"] if z["path"].endswith("_eeg.edf")]
    if len(paths)!=287:
        raise ValueError("check inventory")
    records,errors = {},[]
    with ThreadPoolExecutor(max_workers=14) as pool:
        jobs = {pool.submit(pack,path):path for path in paths}
        for task in as_completed(jobs):
            try:
                key,meta = task.result()
                records[key] = meta
                print(key,"verified",flush=True)
            except Exception as exc:
                errors.append(jobs[task])
                print(jobs[task],str(exc),flush=True)
    if errors or len(records)!=len(paths):
        raise RuntimeError(errors)
    for target, content in (
            (INDEX, json.dumps(records,indent=2,sort_keys=True)+"\n"),
            (DATASET, "".join(records[k]["pack"]+"  "+str(PATH/(k+".bin"))+"\n" for k in sorted(records)))):
        if target.is_file() and target.read_text()!=content:
            raise ValueError(f"{target} differs")
        target.write_text(content)


if __name__=="__main__":
    prepare()
