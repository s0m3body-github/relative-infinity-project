"""Download fixed byte windows, retaining four unmodified channels. No scoring."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
from pathlib import Path
from urllib.error import HTTPError
import csv
import json
import re
import time
from urllib.request import Request, urlopen

ARCHIVE = "https://s3.amazonaws.com/openneuro.org/ds005620/"
TREE = ("https://api.github.com/repos/OpenNeuroDatasets/ds005620/git/trees/"
        "a7ee50741b5625ee54478be73201ecfd4fd904dd?recursive=1")
SCRIPT = ("https://raw.githubusercontent.com/SugarLab/Anesthesia_PCI_Cont/"
          "c3181cffdad638b88c0be249e6fbc692c2b8a01c/Anesthesia%20script%20scores/"
          "Plots/CZ_average_PSD_experience_vs_no.py")
PATH = Path("build/agency-through")
SLICES = PATH/"slices"
SOURCE = Path(__file__).parent
KEY = re.compile(r"sub-(\d+)/eeg/sub-\1_task-(awake_acq-E[CO]|sed2?_acq-rest_run-\d+)_eeg.eeg$")
CHANNELS = ("F3", "F4", "P3", "P4")


def get(url, start=None, stop=None):
    req = Request(url, headers={"User-Agent": "RI-archive-reproduction/1"})
    if start is not None:
        req.add_header("Range", f"bytes={start}-{stop-1}")
    for attempt in range(5):
        try:
            with urlopen(req, timeout=100) as stream:
                if start is not None:
                    prefix = f"bytes {start}-{stop-1}/"
                    if not stream.headers.get("Content-Range", "").startswith(prefix):
                        raise IOError("incorrect byte range")
                data = stream.read()
                if start is not None and len(data) != stop-start:
                    raise IOError("incomplete download")
                return data
        except OSError as exc:
            if isinstance(exc, HTTPError) and exc.code == 416:
                raise
            if attempt == 4:
                raise
            time.sleep(2**attempt)


def digest(data):
    return sha256(data).hexdigest()


def extract(url, name):
    cache = PATH/"headers"/(name+".vhdr")
    target = SLICES/(name+".bin")
    if not cache.exists():
        cache.write_bytes(get(ARCHIVE+url[:-3]+"vhdr"))
    header = cache.read_bytes()
    text = header.decode("utf-8-sig")
    for item in ("DataOrientation=MULTIPLEXED", "BinaryFormat=IEEE_FLOAT_32",
                 "SamplingInterval=200.0", "DataFormat=BINARY"):
        if item not in text.splitlines():
            raise ValueError((url, item))
    width = 4*int(re.search(r"NumberOfChannels=(\d+)", text)[1])
    offsets = []
    for channel in CHANNELS:
        ref, scale = re.search(r"Ch(\d+)="+channel+r",,([^,]+),µV", text).groups()
        if scale != "0.1":
            raise ValueError((url, channel, scale))
        offsets.append(4*(int(ref)-1))
    if not target.exists():
        try:
            data = get(ARCHIVE+url, 35*5000*width, 55*5000*width)
        except HTTPError as exc:
            if exc.code != 416:
                raise
            with urlopen(Request(ARCHIVE+url, method="HEAD"), timeout=60) as head:
                length = int(head.headers["Content-Length"])
            if length >= 55*5000*width:
                raise
            return dict(header=digest(header), path=url, short_bytes=length)
        # Exact byte de-interleaving. No conversion, filter or decimation.
        out = bytearray()
        for src in offsets:
            raw = bytearray(400000)
            for i in range(4):
                raw[i::4] = data[src+i::width]
            out.extend(raw)
        tmp = target.with_suffix(".tmp")
        tmp.write_bytes(out)
        tmp.replace(target)
    raw = target.read_bytes()
    if len(raw) != 1600000:
        raise IOError(name)
    return dict(header=digest(header), path=url, raw=digest(raw))


def prepare():
    SLICES.mkdir(exist_ok=True, parents=True)
    (PATH/"headers").mkdir(exist_ok=True)
    index = json.loads(get(TREE))
    if index["truncated"]:
        raise ValueError("partial inventory")
    table = get(ARCHIVE+"participants.tsv")
    keep = {row["participant_id"][-4:]: int(row["awakenings"])
            for row in csv.DictReader(table.decode("utf-8-sig").splitlines(), delimiter="\t")
            if row["excluded"] == "False"}
    meta = get(SCRIPT)
    report = {}
    for line in meta.decode().splitlines():
        match = re.search(r"sub-(\d+)_task-sed_acq-rest_run-(\d+)_epo.fif", line)
        if match:
            name = ".".join(match.groups())
            if name in report:
                raise ValueError("duplicate report key")
            report[name] = "Y" if line.lstrip().startswith("#") else "N"
    files = {}
    for item in index["tree"]:
        m = KEY.fullmatch(item["path"])
        if m and m[1] in keep:
            code = m[2][-2:] if m[2].startswith("awake") else m[2].split("_")[0]+m[2][-1]
            files[m[1]+"."+code] = item["path"]
    saved = {}
    errors = []
    with ThreadPoolExecutor(max_workers=8) as pool:
        jobs = {pool.submit(extract, url, k): k for k, url in files.items()}
        for future in as_completed(jobs):
            k = jobs[future]
            try:
                saved[k] = future.result()
                print(k, "stored", flush=True)
            except Exception as exc:
                print(k, str(exc), flush=True)
                errors.append(k)
    if errors:
        raise RuntimeError(errors)
    manifest = dict(participants=digest(table), script=digest(meta), episodes=keep,
                    conditional_keys=report, files=saved)
    for target, content in (
        (SOURCE/"files.json", json.dumps(manifest, sort_keys=True, indent=2)+"\n"),
        (Path("rip_queue/datasets/agency-eeg.sha256"),
         "".join(saved[k]["raw"]+"  "+str(SLICES/(k+".bin"))+"\n"
                 for k in sorted(saved) if "raw" in saved[k]))
    ):
        if target.is_file() and target.read_text() != content:
            raise ValueError(f"{target} differs from archive")
        target.write_text(content)


if __name__ == "__main__":
    prepare()
