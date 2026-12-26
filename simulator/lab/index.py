"""Plan replays from Python imports, study definitions and declared scientific dependencies."""
import ast
from collections import defaultdict, deque
from pathlib import Path

from .catalogue import ROOT
from .policy import queue_index

AREAS = ("clocks", "cosmology", "foundations", "gravity", "quantum", "simulator", "synthesis", "rip_queue")


def imports(path, source):
    package = Path(path).parent.parts
    for node in ast.walk(ast.parse(source, filename=path)):
        if isinstance(node, ast.Import):
            for alias in node.names:
                yield alias.name
        if isinstance(node, ast.ImportFrom):
            parts = list(package[:len(package)+1-node.level]) if node.level else []
            if node.module:
                parts += node.module.split(".")
            yield ".".join(parts)
            for alias in node.names:
                yield ".".join([*parts, alias.name])


def python_index(root=ROOT):
    modules = {}
    for area in AREAS:
        for path in (root/area).rglob("*.py"):
            local = path.relative_to(root)
            if not all(p.isidentifier() for p in local.with_suffix("").parts):
                continue
            name = local.parent if local.name == "__init__.py" else local.with_suffix("")
            modules[".".join(name.parts)] = local.as_posix()
    edges = defaultdict(set)
    for name, file in modules.items():
        deps = set(imports(file, (root/file).read_bytes()))
        parent = name.rpartition(".")[0]
        if parent:
            deps.add(parent)
        for dep in deps & modules.keys():
            if dep != name:
                edges[modules[dep]].add(file)
    return edges, set(modules.values())


def closure(edges, changes):
    reached = set(changes)
    queue = deque(changes)
    while queue:
        for child in edges.get(queue.popleft(), ()):
            if child not in reached:
                reached.add(child)
                queue.append(child)
    return reached


def plan(catalogue, changes):
    """Report likely dependents. Never implicitly submit a study or omit unmapped changes."""
    changes = sorted(set(changes))
    edges, counts = queue_index()
    relations, paths = python_index()
    for path, uses in relations.items():
        edges.setdefault(path, set()).update(uses)
    # Importers may merely dispatch unrelated experiments. Only the declared
    # graph determines which scientific claims use a changed assumption.
    affected = catalogue.impact(changes)
    uses = {p for k in affected["experiments"] for p in catalogue.studies[k].paths
            if Path(p).name.startswith("test_")}
    reached = closure(edges, set(changes) | uses)
    studies = {Path(p).stem for p in reached if p.startswith("rip_queue/studies/")}
    tests = sorted(p for p in reached if p in paths and Path(p).name.startswith("test_"))
    pending = set(affected.pop("unmapped"))
    software = set(changes) & paths.union(edges, *edges.values())
    from .providers import routes
    cases = {k: v.source for k, v in routes("ideal").items() if v.source in reached}
    return dict(changes=changes, unmapped=sorted(pending-software), scientific=affected,
                scientifically_mapped=sorted(set(changes)-pending),
                software_mapped=sorted(software),
                awaiting_scientific_classification=sorted(pending),
                registered_case_candidates=cases,
                coverage=dict(**counts, python_files=len(paths),
                              test_modules=sum(Path(p).name.startswith("test_") for p in paths)),
                test_modules=tests,
                recipes=sorted(Path(p).stem for p in reached if p.startswith("rip_queue/recipes/")),
                suggested_studies=sorted(studies | set(affected["studies"]) | {"architecture-review"}),
                limitations="Static imports and declared inputs. Review dynamic imports, files and external inputs.")
