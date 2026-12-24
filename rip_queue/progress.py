"""Report progress within a legacy queue step. The worker's receipt commits the step."""

import json
import os
from pathlib import Path
import re
import stat
import tempfile


def validate(completed, total, unit):
    if (type(completed) is not int or type(total) is not int or not 0 <= completed <= total
        or not 1 <= total < 2**53 or not isinstance(unit, str) or not 1 <= len(unit) <= 64
        or not unit.isprintable()):
        raise ValueError("Expected a finite unit count and a printable unit name")
    return dict(completed=completed, total=total, unit=unit)


def report(completed, total, unit):
    record = validate(completed, total, unit)
    token = os.environ.get("RIP_STEP_TOKEN")
    if token is None:
        return
    if not re.fullmatch(r"[a-f0-9]{32}", token):
        raise ValueError("Invalid step token")
    parent = Path(os.environ["RIP_WORK"]) / "receipts"
    with tempfile.NamedTemporaryFile(dir=parent, delete=False) as stream:
        tmp = Path(stream.name)
        try:
            stream.write(json.dumps(record).encode())
            stream.flush()
            os.fchmod(stream.fileno(), 0o640)
            tmp.replace(parent / (token + ".progress"))
        finally:
            tmp.unlink(missing_ok=True)


def read(state, row):
    token = row["token"]
    if row["status"] != "running" or not token or not re.fullmatch(r"[a-f0-9]{32}", token):
        return None
    # Open the job-writable directory and file without following links.
    flags = os.O_RDONLY | os.O_NOFOLLOW
    try:
        folder = os.open(state / "runs" / row["id"] / "receipts", flags | os.O_DIRECTORY)
        try:
            fd = os.open(token + ".progress", flags | os.O_NONBLOCK, dir_fd=folder)
            with os.fdopen(fd, "rb") as stream:
                info = os.fstat(fd)
                if stat.S_ISREG(info.st_mode) and info.st_size <= 1024:
                    return validate(**json.loads(stream.read(1025)))
        finally:
            os.close(folder)
    except (OSError, ValueError, TypeError):
        return None
