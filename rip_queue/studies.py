"""Git-pinned study graphs. No submitter process survives the HTTP request."""

from collections import Counter
from functools import lru_cache
from itertools import product
import json
import math
from pathlib import PurePosixPath
import re
import time

from . import catalog
from .data import NAME
from .store import encode, uid, UnknownRun

MAX_JOBS = 512


@lru_cache(maxsize=8)
def catalogue(rev):
    found = {}
    for path in (
        catalog.git("ls-tree", "-r", "--name-only", rev, "rip_queue/studies/")
        .decode()
        .splitlines()
    ):
        p = PurePosixPath(path)
        if (
            p.parent.as_posix() == "rip_queue/studies"
            and p.suffix == ".json"
            and NAME.fullmatch(p.stem)
        ):
            found[p.stem] = json.loads(catalog.blob(rev, path))
    return found


def expand(spec):
    """Only edges to earlier stages. Bound the full product before enumerating."""
    if not spec.get("title") or not spec.get("stages"):
        raise ValueError("A study needs a title and stages")
    seen = set()
    jobs = []
    for stage in spec["stages"]:
        name = stage.get("name", "")
        after = stage.get("after", [])
        grid = stage.get("grid", {})
        if (
            not NAME.fullmatch(name)
            or name in seen
            or not isinstance(after, list)
            or not set(after) <= seen
            or len(set(after)) != len(after)
            or not stage.get("recipe")
            or set(stage) - {"name", "recipe", "grid", "after"}
        ):
            raise ValueError("Use unique stages and name only earlier prerequisites")
        if not isinstance(grid, dict) or any(
            not isinstance(axis, list)
            or not axis
            or len(set(map(encode, axis))) != len(axis)
            for axis in grid.values()
        ):
            raise ValueError("Each grid axis needs distinct values")
        if len(jobs) + math.prod(map(len, grid.values())) > MAX_JOBS:
            raise ValueError("Study exceeds 512 attempts")
        for values in product(*grid.values()):
            jobs.append((name, stage["recipe"], dict(zip(grid, values)), after))
        seen.add(name)
    return jobs


def submit(store, body):
    """Resolve outside the transaction, then atomically persist all roles and dependencies."""
    name, key = body.get("study"), body.get("key")
    if (
        not isinstance(name, str)
        or not NAME.fullmatch(name)
        or not isinstance(key, str)
        or not re.fullmatch(r"[a-zA-Z0-9_.-]{1,120}", key)
        or set(body) - {"study", "key", "revision"}
    ):
        raise ValueError("Supply a study name, revision and stable request key")
    request = dict(study=name, revision=body.get("revision", "main"))
    prior = store.submission(key, request)
    if prior:
        return prior
    rev = catalog.revision(request["revision"])
    spec = catalogue(rev).get(name)
    if spec is None:
        raise ValueError("Unknown study at this revision")
    groups = {}
    plans = []
    for stage, recipe, params, after in expand(spec):
        plan = dict(catalog.plan(recipe, rev, params))
        if after:
            plan["after"] = [job for parent in after for job in groups[parent]]
        job = uid()
        groups.setdefault(stage, []).append(job)
        plans.append((job, encode(plan)))
    if hasattr(store, "stage"):
        store.stage([json.loads(plan) for _, plan in plans], set(job for job, _ in plans))
    with store.connection(True) as c:
        payload = encode(request)
        prior = store._existing(c, key, payload)
        if prior:
            return prior
        sid = uid()
        now = time.time()
        c.executemany(
            "INSERT INTO runs(id,family,attempt,plan,created,updated) VALUES(?,?,1,?,?,?)",
            [
                (j, j, p, now + i * 1e-6, now + i * 1e-6)
                for i, (j, p) in enumerate(plans)
            ],
        )
        c.execute(
            "INSERT INTO studies(id,created,spec) VALUES(?,?,?)",
            (
                sid,
                now,
                encode(
                    dict(
                        study=name,
                        revision=rev,
                        title=spec["title"],
                        stages=[dict(name=k, ids=v) for k, v in groups.items()],
                    )
                ),
            ),
        )
        store._remember(c, key, payload, sid)
    return sid


def _read(c, sid):
    record = c.execute("SELECT * FROM studies WHERE id=?", (sid,)).fetchone()
    if not record:
        raise UnknownRun(sid)
    info = json.loads(record["spec"])
    ids = [j for stage in info["stages"] for j in stage["ids"]]
    records = {
        r["id"]: dict(r)
        for r in c.execute(
            """
        SELECT id,status,step,verdict,execution_host AS host,cpu,updated,
            json_extract(plan,'$.parameters') AS params,json_array_length(plan,'$.steps') AS total,
            json_extract(plan,'$.after') AS parents
        FROM runs WHERE id IN (SELECT value FROM json_each(?))""",
            (encode(ids),),
        )
    }
    for r in records.values():
        r["parameters"] = json.loads(r.pop("params"))
        parents = json.loads(r.pop("parents") or "[]")
        r["waiting"] = r["status"] == "queued" and any(
            records[j]["status"] != "completed" for j in parents
        )
        if (r["status"] == "running" or r["step"]) and not r["host"]:
            r["host"] = "brain"
    for stage in info["stages"]:
        stage["jobs"] = [records[j] for j in stage.pop("ids")]
    counts = Counter(r["status"] for r in records.values())
    return dict(
        info,
        id=sid,
        created=record["created"],
        counts=dict(counts),
        total=len(ids),
        waiting=sum(r["waiting"] for r in records.values()),
        cpu=sum(r["cpu"] for r in records.values()),
    )


def read(store, sid):
    with store.connection() as c:
        c.execute("BEGIN")
        return _read(c, sid)


def overview(store, focus=None):
    rev = catalog.revision("main")
    templates = [
        dict(name=k, title=v["title"], total=len(expand(v)))
        for k, v in catalogue(rev).items()
    ]
    with store.connection() as c:
        c.execute("BEGIN")
        rows = c.execute(
            """SELECT id FROM studies s WHERE s.id IN
                 (SELECT id FROM studies ORDER BY created DESC LIMIT 12)
               OR EXISTS (SELECT 1 FROM json_each(s.spec,'$.stages') stages,
                 json_each(stages.value,'$.ids') jobs JOIN runs r ON r.id=jobs.value
                 WHERE r.status IN ('queued','running'))
               ORDER BY created DESC"""
        ).fetchall()
        if focus and re.fullmatch(r"[a-f0-9]{32}", focus):
            wanted = c.execute("SELECT id FROM studies WHERE id=?", (focus,)).fetchall()
            rows = wanted + [r for r in rows if r["id"] != focus]
        reports = [_read(c, r["id"]) for r in rows]
    return dict(revision=rev, templates=templates, studies=reports)
