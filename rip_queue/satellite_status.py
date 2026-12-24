"""Publish resource and checkpoint counters for the satellite's research services."""

import json
import os
from pathlib import Path
import re
import socket
import subprocess
import time

from .capacity import CGROUP, Rates, host_cpu, numbers, physical_memory


UNITS = ("rip-hydrogen-satellite.service", "rip-hydrogen-profile.service")
STATE = Path("/var/lib/rip-hydrogen-satellite")
OUTPUT = Path("/run/rip-host-status/snapshot.json")
HASH = r"[a-f0-9]{64}"


def services():
    fields = "Id,LoadState,ActiveState,Result,WorkingDirectory,ControlGroup,InvocationID,ExecStart"
    result = subprocess.run(
        ["systemctl", "show", "--property=" + fields, *UNITS, "rip-federated-task.service", "rip.slice"],
        capture_output=True, text=True, timeout=4, check=True,
    )
    return {row["Id"]: row for block in result.stdout.strip().split("\n\n")
            if (row := dict(line.split("=", 1) for line in block.splitlines()))}


def usage(units, rates):
    memory = percent = 0
    cpu_known = memory_known = True
    for unit in units:
        group = unit["ControlGroup"]
        if not group:
            if unit["ActiveState"] in ("activating", "active", "deactivating"):
                memory_known = cpu_known = False
            continue
        path = CGROUP / group.lstrip("/")
        try:
            memory += int((path / "memory.current").read_text())
            seconds = int(numbers(path / "cpu.stat")["usage_usec"]) / 1e6
            rate = rates.percent((group, unit["InvocationID"]), seconds)
            if rate is None:
                cpu_known = False
            else:
                percent += rate
        except OSError:
            memory_known = cpu_known = False
    return dict(memory=memory if memory_known else None, percent=percent if cpu_known else None)


def progress(unit, directory, pattern, final, total):
    active = unit.get("ActiveState")
    finished = final is not None and final.is_file()
    files = list(directory.glob(pattern)) if directory else []
    stamps = [p.stat().st_mtime for p in files]
    if finished:
        stamps.append(final.stat().st_mtime)
    if active == "failed" or unit.get("Result") not in (None, "", "success"):
        state = "failed"
    elif active in ("active", "activating", "deactivating"):
        state = "running"
    elif finished:
        state = "completed"
    else:
        state = "interrupted" if files else "pending"
    return dict(state=state, done=len(files), total=total, last_checkpoint=max(stamps, default=None),
                attempt=unit.get("InvocationID") or None)


def campaign(units):
    search, profile = (units[name] for name in UNITS)
    release = Path(search["WorkingDirectory"]).name
    if not re.fullmatch(HASH, release):
        return None
    root = STATE / release
    try:
        config = json.loads((root / "campaign.json").read_bytes())
    except FileNotFoundError:
        return dict(id=release, protocol=None, phases={})
    if config["release"] != release:
        raise ValueError("Mismatched campaign")
    protocol = config["protocol"]
    if not re.fullmatch(r"[a-z0-9-]+", protocol):
        raise ValueError("Unexpected protocol")
    shards = config["shards"]
    search_phase = progress(search, root, protocol + "-*.json", root / "summary.json", shards)
    if config.get("profile") is False:
        return dict(id=release, protocol=protocol, phases=dict(search=search_phase))
    match = re.search(r"/profiles/(" + HASH + r")\.py\b", profile["ExecStart"])
    folder = final = None
    if match and profile["WorkingDirectory"] == search["WorkingDirectory"]:
        folder = root / ("profile-" + match[1])
        final = root / "profile-summary.json"
        # A previous code revision can have left a final marker at the same path.
        if final.exists() and json.loads(final.read_bytes()).get("code") != match[1]:
            final = None
    else:
        profile = {}
    return dict(id=release, protocol=protocol, phases=dict(
        search=search_phase, profile=progress(profile, folder, "*.json", final, 2 * shards)))


def sample(rates):
    units = services()
    rates.start(time.monotonic())
    logical = os.cpu_count()
    mem = physical_memory()
    return dict(version=1, host=socket.gethostname(), at=time.time(), logical=logical,
                cpu_busy=host_cpu(rates, logical), load1=os.getloadavg()[0],
                memory_total=mem["MemTotal"], memory_available=mem["MemAvailable"],
                experiments=usage(units.values(), rates), campaign=campaign(units))


if __name__ == "__main__":
    rates = Rates()
    while True:
        snapshot = sample(rates)
        tmp = OUTPUT.with_suffix(".tmp")
        tmp.write_text(json.dumps(snapshot, allow_nan=False))
        tmp.replace(OUTPUT)
        time.sleep(5)
