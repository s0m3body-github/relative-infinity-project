"""Resolve a recipe, its numerical inputs and its environment at a private Git commit."""

from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
import tempfile
from .data import NAME, members
from .capacity import MEMORY_LIMIT

BARE = Path(os.environ.get("RIP_GIT", "/srv/git/rip-runtime.git"))
STATE = Path(os.environ.get("RIP_STATE", "/var/lib/rip/queue"))
DATA = Path(os.environ.get("RIP_DATA", "/var/lib/rip/data"))
ENVS = Path(os.environ.get("RIP_ENVS", "/opt/rip-queue/envs"))
SHA = re.compile(r"[0-9a-f]{40}")
MODULE = re.compile(r"[a-zA-Z_]\w*(?:\.[a-zA-Z_]\w*)*")


def git_args(*args):
    return ["git", "-c", "safe.directory=" + str(BARE), "--git-dir=" + str(BARE), *args]


def git(*args):
    return subprocess.check_output(
        git_args(*args), stderr=subprocess.DEVNULL, timeout=20
    )


def revision(ref):
    if ref in ("", "main", None):
        return git("rev-parse", "refs/heads/main").decode().strip()
    if not isinstance(ref, str) or not SHA.fullmatch(ref):
        raise ValueError("Use main or a full private commit")
    if subprocess.run(
        git_args("merge-base", "--is-ancestor", ref, "refs/heads/main"),
        stderr=subprocess.DEVNULL,
    ).returncode:
        raise ValueError("The revision is outside the private main history")
    return ref


@lru_cache(maxsize=256)
def blob(rev, path):
    return git("show", f"{rev}:{path}")


@lru_cache(maxsize=16)
def recipes(rev):
    found = {}
    for path in (
        git("ls-tree", "-r", "--name-only", rev, "rip_queue/recipes/")
        .decode()
        .splitlines()
    ):
        p = Path(path)
        if (
            p.parent.as_posix() != "rip_queue/recipes"
            or p.suffix != ".json"
            or not NAME.fullmatch(p.stem)
        ):
            continue
        r = json.loads(blob(rev, path))
        if not isinstance(r.get("steps"), list) or not 1 <= len(r["steps"]) <= 4096:
            raise ValueError("Invalid recipe steps")
        if not all(MODULE.fullmatch(s["module"]) for s in r["steps"]):
            raise ValueError("Invalid recipe entry point")
        found[p.stem] = r
    return found


def parameters(fields, provided):
    if not isinstance(provided, dict) or set(provided) - set(fields):
        raise ValueError("Unknown parameter")
    values = {}
    for k, s in fields.items():
        v = provided.get(k, s["default"])
        if s["type"] == "choice":
            if v not in s["choices"]:
                raise ValueError(f"Unknown choice for {k}")
        elif s["type"] == "integer":
            if type(v) is not int or not s["min"] <= v <= s["max"]:
                raise ValueError(f"Invalid integer for {k}")
        elif s["type"] == "identifier":
            if not isinstance(v, str) or not re.fullmatch(
                r"[a-z0-9][a-z0-9-]{0,95}", v
            ):
                raise ValueError(f"Invalid identifier for {k}")
        else:
            raise ValueError("Unknown parameter type")
        values[k] = v
    return values


def plan(recipe, ref, provided):
    rev = revision(ref)
    if not isinstance(recipe, str) or recipe not in recipes(rev):
        raise ValueError("Unknown experiment at this revision")
    r = recipes(rev)[recipe]
    memory_class = r.get("memory_class", "heavy")
    if memory_class not in MEMORY_LIMIT:
        raise ValueError("Invalid job memory class")
    params = parameters(r.get("parameters", {}), provided)
    datasets = {}
    for name in dict.fromkeys(["repository", *r.get("datasets", [])]):
        if not NAME.fullmatch(name):
            raise ValueError("Invalid input set")
        h = hashlib.sha256(blob(rev, f"rip_queue/datasets/{name}.sha256")).hexdigest()
        if not (DATA / h / "verified.json").is_file():
            raise ValueError(f"Dataset {name} has not been seeded at this revision")
        datasets[name] = h
    env = hashlib.sha256(blob(rev, "rip_queue/requirements.lock")).hexdigest()
    if not (ENVS / env / ".ready").is_file():
        raise ValueError("The numerical environment requires provisioning")
    steps = []
    for s in r["steps"]:
        args = [
            str(params[a[1:-1]]) if re.fullmatch(r"\{[a-z_]+\}", a) else a
            for a in s.get("args", [])
        ]
        if not all(
            isinstance(a, str) and len(a) <= 1024 and "\x00" not in a for a in args
        ):
            raise ValueError("Invalid argument")
        steps.append(dict(name=s["name"], module=s["module"], args=args))
    return dict(
        recipe=recipe,
        title=r["title"],
        revision=rev,
        parameters=params,
        memory_class=memory_class,
        datasets=datasets,
        environment=env,
        steps=steps,
    )


def checkout(plan):
    root = STATE / "sources"
    root.mkdir(exist_ok=True)
    rev = plan["revision"]
    final = root / rev
    if final.exists():
        os.utime(final, None)
        return final
    temp = Path(tempfile.mkdtemp(dir=root))
    temp.chmod(0o750)
    try:
        with subprocess.Popen(git_args("archive", rev), stdout=subprocess.PIPE) as proc:
            with tarfile.open(fileobj=proc.stdout, mode="r|") as archive:
                archive.extractall(temp, filter="data")
            if proc.wait():
                raise RuntimeError("Private Git archive failed")
        for name in members(temp / "rip_queue/datasets/repository.sha256"):
            dest = temp / name
            if dest.exists() or dest.is_symlink():
                raise ValueError("Repository input collides with tracked source")
            if not dest.resolve().is_relative_to(temp):
                raise ValueError("Input escapes source checkout")
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.symlink_to(
                Path("/inputs") / plan["datasets"]["repository"] / "files" / name
            )
        (temp / "build").mkdir(exist_ok=True)
        temp.rename(final)
    finally:
        if temp.exists():
            shutil.rmtree(temp)
    return final
