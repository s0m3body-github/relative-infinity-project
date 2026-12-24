"""Read bounded job evidence and host metrics for the dashboard and client."""

from functools import lru_cache
import hashlib
import json
from pathlib import Path
import shutil
import time
from . import catalog, federated_status, fleet, memory_review, progress
from .worker import real_file
from .capacity import DISK_FLOOR, step_started


def public(row):
    p = row["plan"]
    steps = p["steps"]
    return {
        k: row[k]
        for k in (
            "id",
            "family",
            "attempt",
            "status",
            "intent",
            "step",
            "created",
            "updated",
            "ended",
            "verdict",
            "detail",
            "pinned",
            "acknowledged",
            "cpu",
            "rss",
            "raw_bytes",
            "evidence_bytes",
            "purged",
        )
    } | ({"execution_host":row["execution_host"]} if row.get("execution_host") else {}) | dict(
        title=p["title"],
        recipe=p["recipe"],
        revision=p["revision"],
        parameters=p["parameters"],
        total=len(steps),
        labels=[s["name"] for s in steps],
        **({"after": p["after"]} if p.get("after") else {}),
    )


def telemetry(*, include_stale=False):
    try:
        sample = json.loads((catalog.STATE / "telemetry.json").read_bytes())
        return sample if include_stale or time.time() - sample["at"] < 20 else {}
    except (OSError, ValueError):
        return {}


def live_job(row, jobs):
    current = jobs.get(row["id"])
    if row["status"] == "running" and current and current["token"] == row["token"]:
        return {k: v for k, v in current.items() if k != "token"}
    return None


def display(row, now):
    saved = row["saved_seconds"]
    result = public(row)
    if row["status"] == "running":
        result["host"] = row["execution_host"] or "brain"
    elif row["status"] != "queued":
        result["host"] = row["execution_host"] or ("brain" if row["step"] or row["has_receipt"] else None)
    else:
        result["host"] = None
        result["waiting_for_parents"] = bool(row["waiting_for_parents"])
    started = step_started(catalog.STATE, row) if row["status"] == "running" else None
    reported = progress.read(catalog.STATE, row)
    if reported:
        result["progress"] = reported
    if row.get("execution_host") and row["status"] == "running":
        sample = fleet.pool_jobs(catalog.STATE, row["execution_host"]).get(row["id"], {})
        if sample.get("token") == row["token"]:
            started = sample.get("started")
            if sample.get("progress"):
                result["progress"] = sample["progress"]
    stop = row["ended"] if row["ended"] is not None else now
    result["timing"] = dict(
        elapsed_seconds=max(0, stop - row["created"]),
        saved_seconds=saved,
        step_started=started,
        checkpoint_seconds=saved
        + (max(0, now - started) if started is not None else 0),
    )
    return result


@lru_cache(maxsize=1)
def input_sizes(bucket):
    values = []
    for f in catalog.DATA.glob("*/verified.json"):
        try:
            values.append(json.loads(f.read_bytes()))
        except (OSError, ValueError):
            continue
    return dict(
        sets=len(values),
        bytes=sum(v["bytes"] for v in values),
        files=sum(v["files"] for v in values),
    )


DASHBOARD_PAGE_SIZE = 10


def display_rows(runs, jobs, now, compact=False):
    rows = []
    for run in runs:
        row = display(run, now)
        live = live_job(run, jobs)
        if compact:
            display_progress = row
            row = {key: row[key] for key in (
                "id", "family", "attempt", "status", "intent", "step", "created", "ended",
                "verdict", "title", "parameters", "total", "pinned", "acknowledged", "timing", "host",
            )}
            if run["status"] == "queued":
                row["waiting_for_parents"] = display_progress["waiting_for_parents"]
            if display_progress.get("execution_host"):
                row["execution_host"] = display_progress["execution_host"]
            if "progress" in display_progress:
                row["progress"] = display_progress["progress"]
            row["latest"] = bool(run["latest"])
            row["timing"] = {key: row["timing"][key] for key in ("saved_seconds", "step_started")}
            if live:
                row["live"] = {key: live[key] for key in ("available", "percent", "memory") if key in live}
        elif live:
            row["live"] = {key: value for key, value in live.items() if key != "processes"}
            row["live"]["process_count"] = len(live.get("processes", []))
        rows.append(row)
    return rows


def overview(store, *, page=None, recipe_revision=None, include_recipes=True, view="all"):
    sample = telemetry()
    jobs = sample.pop("jobs", {})
    for host in fleet.SATELLITES:
        jobs.update(fleet.pool_jobs(catalog.STATE,host))
    now = time.time()
    reclaimable_before = now - 30 * 86400
    if page is None:
        runs = store.timed_runs()
        totals = dict(
            raw=sum(run["raw_bytes"] for run in runs),
            evidence=sum(run["evidence_bytes"] for run in runs),
            pinned=sum(run["raw_bytes"] + run["evidence_bytes"] for run in runs if run["pinned"]),
            reclaimable=sum(run["raw_bytes"] for run in runs
                if run["acknowledged"] and not run["pinned"] and run["status"] == "completed"
                and run["ended"] and run["ended"] <= reclaimable_before),
        )
    else:
        runs, page, totals = store.dashboard_page(page, DASHBOARD_PAGE_SIZE, reclaimable_before, view)
    disk = shutil.disk_usage(catalog.STATE)
    revision = catalog.revision("main")
    result = dict(
        server_time=now,
        memory_review=memory_review.latest(catalog.STATE),
        queue=store.control(),
        runs=display_rows(runs, jobs, now, compact=page is not None),
        revision=revision,
        live=sample.get("experiments", dict(memory=0, cpu=0)),
        capacity=sample,
        storage=dict(
            free=disk.free,
            total=disk.total,
            floor=DISK_FLOOR,
            inputs=input_sizes(int(now / 60)),
            **{key: totals[key] for key in ("raw", "evidence", "pinned", "reclaimable")},
            memory_available=sample.get("memory_available"),
        ),
    )
    if page is not None:
        result.update(page=page, page_size=DASHBOARD_PAGE_SIZE, view=view, matching=totals["matching"],
                      replicated=federated_status.latest(),
                      hosts=fleet.hosts(catalog.STATE, sample or telemetry(include_stale=True), totals["by_host"]),
                      counts={key: totals[key] for key in ("total", "running", "queued")})
    if include_recipes and recipe_revision != revision:
        result["recipes"] = [
            dict(id=key, title=recipe["title"], description=recipe.get("description", ""),
                 parameters=recipe.get("parameters", {}), steps=len(recipe["steps"]))
            for key, recipe in catalog.recipes(revision).items()
        ]
    return result


def detail(store, job):
    row = store.timed_runs(job)[0]
    root = catalog.STATE / "runs" / job
    entries = store.receipts(job)
    logs = root / "logs"
    tail = ""
    if logs.is_dir() and not logs.is_symlink():
        files = sorted(
            (f for f in logs.glob("*.log") if real_file(f)),
            key=lambda f: f.stat().st_mtime,
        )
        if files:
            with files[-1].open("rb") as stream:
                stream.seek(0, 2)
                stream.seek(max(0, stream.tell() - 6000))
                tail = stream.read().decode(errors="replace")
    return dict(
        run=display(row, time.time()),
        latest=bool(row["latest"]),
        memory_review=memory_review.read(catalog.STATE / "memory-reviews" / (row["id"] + ".json")),
        receipts=entries,
        log=tail,
        live=live_job(row, fleet.pool_jobs(catalog.STATE, row["execution_host"])
                      if row["execution_host"] else telemetry().get("jobs", {})),
    )


def bundle(store, job):
    row = store.get(job)
    if row["status"] not in ("completed", "failed", "cancelled"):
        raise ValueError("Evidence is available after this attempt ends")
    folder = catalog.STATE / "runs" / job / "evidence"
    files = {}
    size = 0
    if folder.is_dir() and not folder.is_symlink():
        for f in sorted(folder.iterdir()):
            if f.suffix != ".json" or not real_file(f):
                continue
            size += f.stat().st_size
            if size > 16 * 1024**2:
                raise ValueError("Compact evidence exceeds 16 MiB")
            b = f.read_bytes()
            files[f.name] = dict(
                sha256=hashlib.sha256(b).hexdigest(), data=json.loads(b)
            )
    record = public(row)
    for field in ("pinned", "acknowledged", "raw_bytes", "evidence_bytes", "purged"):
        del record[field]
    return dict(
        schema=1,
        run=record,
        environment=row["plan"]["environment"],
        inputs=row["plan"]["datasets"],
        receipts=store.receipts(job),
        files=files,
    )
