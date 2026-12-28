"""Check source boundaries and queue metadata without importing any physical model."""
import ast
from collections import defaultdict
from pathlib import Path
import re

from .catalogue import ROOT, contained, read

# Inner layers receive values, never paths, results, targets or scheduler handles.
IMPORTS = {
    "contracts": {"math", "dataclasses", "typing"},
    "models": {"math", "contracts"},
    "solvers": {"math", "contracts"},
    "references": {"math", "contracts"},
    "observation": {"math", "contracts"},
    "binding": {"math", "decimal"},
    "clock_memory": {"math"},
    "bound": {"math", "binding", "fractions"},
    "receiver": {"math", "bound"},
    "radial": {"math", "fractions"},
    "transverse": {"math"},
    "maxwell": {"math", "decimal", "binding", "transverse"},
    "dressing": {"math", "bound", "binding", "receiver"},
    "collective": {"math", "bound", "receiver"},
    "signals": {"math", "bound", "collective"},
    "cavity": {"math", "bound", "collective"},
    "shell": {"math", "bound", "collective"},
}
NAME = re.compile(r"[a-z][a-z0-9-]{0,62}")
# Their recipe descriptions are public, while deployment code stays on the cluster.
OPERATIONS = {("queue-drill", "rip_queue.ha_drill"),
              ("queue-drill-score", "rip_queue.ha_drill"),
              ("queue-handover", "rip_queue.ha_audit")}


def check_imports(layer, source):
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.Import):
            modules = [a.name for a in node.names]
        elif isinstance(node, ast.ImportFrom):
            modules = [node.module] if node.module else [a.name for a in node.names]
            if node.level > 1:
                raise ValueError(f"{layer} cannot import parent packages")
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            if node.func.id in {"open", "__import__", "eval", "exec"}:
                raise ValueError(f"Forbidden dependency in {layer} at line {node.lineno}")
            continue
        else:
            continue
        if not set(modules) <= IMPORTS[layer]:
            raise ValueError(f"{layer} cannot depend on {modules} at line {node.lineno}")


def queue_index(root=ROOT):
    """Reverse edges from entry modules and recipes to studies, without running the scheduler."""
    edges = defaultdict(set)
    recipes = {}
    external = set()
    for path in sorted((root/"rip_queue/recipes").glob("*.json")):
        name = path.stem
        recipe = read(path)
        if not NAME.fullmatch(name) or not recipe.get("steps"):
            raise ValueError(f"Invalid recipe {name}")
        for step in recipe["steps"]:
            module = step["module"]
            if not all(token.isidentifier() for token in module.split(".")):
                raise ValueError(f"Invalid module {module}")
            if module == "unittest":
                for arg in step.get("args", []):
                    if ".test_" in arg and all(part.isidentifier() for part in arg.split(".")):
                        edges[arg.replace(".", "/") + ".py"].add(path.relative_to(root).as_posix())
                continue
            location = module.replace(".", "/")
            if (name, module) in OPERATIONS and not (root/"rip_queue/client.py").exists():
                external.add(name)
                continue
            filename = location + ".py" if (root/(location + ".py")).is_file() else location + "/__main__.py"
            contained(root, filename)
            edges[filename].add(path.relative_to(root).as_posix())
        recipes[name] = recipe
    studies = {}
    for path in sorted((root/"rip_queue/studies").glob("*.json")):
        study = read(path)
        if not NAME.fullmatch(path.stem) or not study.get("stages"):
            raise ValueError(f"Invalid study {path.name}")
        seen = set()
        for stage in study["stages"]:
            recipe = stage["recipe"]
            name = stage["name"]
            if (name in seen or not set(stage.get("after", [])) <= seen or recipe not in recipes
                    or not stage.get("grid", {}).keys() <= recipes[recipe].get("parameters", {}).keys()):
                raise ValueError(f"Invalid study edge in {path.name} at {name}")
            edges[f"rip_queue/recipes/{recipe}.json"].add(path.relative_to(root).as_posix())
            seen.add(name)
        studies[path.stem] = study
    if not recipes or not studies:
        raise ValueError("Missing scheduler metadata")
    return edges, dict(recipes=len(recipes), studies=len(studies), operator_only=sorted(external))


def lint(catalogue):
    from .validation import register_index

    for layer in IMPORTS:
        check_imports(layer, Path(__file__).with_name(layer+".py").read_text())
    for path in Path(__file__).parent.rglob("*.py"):
        for node in ast.walk(ast.parse(path.read_bytes())):
            if isinstance(node, ast.Import):
                names = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom):
                names = [node.module or ""]
            else:
                continue
            if any(name.split(".")[0] == "rip_queue" for name in names):
                raise ValueError(f"Scheduler import in portable layer {path.name}")
    _, counts = queue_index()
    cases = register_index()
    providers = {c["source_file"] for c in cases.values()}
    for name in providers:
        contained(ROOT, name)
    return dict(**counts, experiments=len(catalogue.studies), assumptions=len(catalogue.assumptions),
                historical_cases=len(cases), providers=len(providers),
                linked_cases=sum(bool(r["physical_assumptions"]) for r in cases.values()),
                reference_only_with_controls=sum(bool(r["challenge"]) for r in cases.values()),
                inventory_links=sum(bool(r["dependencies"]) for r in cases.values()),
                evidence_mode="static_validation",
                protected_modules=sorted(IMPORTS),
                pinned_sources=len({p for s in catalogue.studies.values() for p in s.record["sources"]}))
