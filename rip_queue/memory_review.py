"""Preserve an owner's large-job memory review on Brain after the cgroup disappears."""

import json
import time

from .data import save


def read(path):
    try:
        return json.loads(path.read_bytes())
    except FileNotFoundError:
        return None


def latest(state):
    files = (state / "memory-reviews").glob("*.json")
    newest = max(files, key=lambda p: p.stat().st_mtime_ns, default=None)
    return read(newest) if newest else None


def cause(stats, limit):
    events = stats.get("memory_events", {})
    if events.get("oom_kill", 0) or events.get("oom", 0):
        return "out-of-memory event"
    if (
        events.get("max", 0)
        and stats.get("memory", 0) >= 0.98 * limit
        and stats.get("memory_full_avg60", 0) >= 10
    ):
        return "hard-limit hits under memory pressure"
    return None


def record(state, row, reason, stats, limit, host_available):
    path = state / "memory-reviews" / (row["id"] + ".json")
    old = read(path)
    if (
        old
        and old["step"] == row["step"]
        and (old["reason"] == reason or old["reason"] == "out-of-memory event")
    ):
        return
    note = dict(
        id=row["id"],
        recipe=row["plan"]["recipe"],
        parameters=row["plan"]["parameters"],
        step=row["step"],
        at=time.time(),
        reason=reason,
        hard_limit_bytes=limit,
        cgroup_peak_bytes=stats.get("peak"),
        memory_events=stats.get("memory_events"),
        memory_full_avg60=stats.get("memory_full_avg60"),
        host_available_bytes=host_available,
    )
    save(path, note)
