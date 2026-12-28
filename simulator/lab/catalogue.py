"""Versioned contracts. Read the original pinned evidence without rewriting it."""
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
import re
from zipfile import ZipFile

from .clock_memory import CHECKS as CLOCK_STUDIES

ROOT = Path(__file__).resolve().parents[2]
SPECS = Path(__file__).with_name("specs")
RESOURCES = {"components", "preparation", "precision", "energy", "duration", "robustness", "reuse"}
MATRIX = "simulator/lab/specs/matrix.v1.json"
PINS = {
    "assumptions.v15.json": "0ca7fad6b0184a6bfe684c1fa77e6c7dc8130bd3fc75e2a24fe2c56295932d36",
    "assumptions.v14.json": "8da63440caaf989d9da03d15df162366473f8c781b34ca3266c656afdca2e52c",
    "assumptions.v13.json": "c26b26a4d1595bb23f1c18b03ee078a8926f94c08c2b845ce16f1c774e06ea8a",
    "assumptions.v12.json": "a8369e8c87e425c80b7d19c69368371ffd0f7de3e07acc851e02653cdcaff81d",
    "assumptions.v11.json": "6e5e34cd93b4dbd4a8908df18d7148a63ffc929e667781f7b22f9f6672990144",
    "assumptions.v10.json": "34a4508075c78840cebef0814c069429fefc7519e1bb8bf9da265c5242ca00f5",
    "assumptions.v9.json": "4f3a3ce30457223d4d6ee980ac87da990bb932911ca9423e421a9c0e4b0da9ae",
    "assumptions.v8.json": "84f844cfba8554d0d8f6cf1f50ae11a7a3107120c9c697ce9ee52167f369311b",
    "assumptions.v7.json": "963636157b1f07f245061bd4187f1e87f53642e28e402ef977a41f43a93e6084",
    "assumptions.v6.json": "7ccc769bc5bf06d4e967024fb9c7dd260d03d023438d46e369a51bae9a58b82e",
    "assumptions.v5.json": "ed0e4a28100a3bdb55bca99fc8c73588b31d359b298f0e3a5b8dad33c895c1aa",
    "assumptions.v4.json": "f8394c2a80979942caaf6b753a7688e9b54c21a775f6471d237164be3ad8f281",
    "assumptions.v3.json": "4d2b535c5479346f77dea73dcf251b9638388c4f73d2adc510f1c13868e7c278",
    "assumptions.v2.json": "e76c46f9a5283f2df3c51d7025ef1529570f7695ba719a2dab5a3849da58c6a1",
    "assumptions.v1.json": "26c4034af6cc3aff6adf82c896f68425f6fd27057c775b4cd1d01dc9f7581b72",
    "matrix.v1.json": "bd42d023c3bb52adf03b68a312781eedb438a0d25e36989c34cace49fbd9966a",
}


def unique(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate key {key}")
        result[key] = value
    return result


def read(path):
    return json.loads(path.read_bytes(), object_pairs_hook=unique)


def contained(root, name):
    path = (root/name).resolve()
    if not name or Path(name).is_absolute() or not path.is_relative_to(root) or not path.is_file():
        raise ValueError(f"Missing or uncontained file {name}")
    return path


def verify_pin(root, name, digest):
    path = contained(root, name)
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Changed input {name}. Preserve the original and issue a new version.")
    return path


def versioned(term):
    """Unqualified names in issued contracts always refer to v1."""
    return term if "." in term else term + ".v1"


def definitions(directory=SPECS):
    terms = {}
    for path in sorted(directory.glob("assumptions.v*.json")):
        version = path.stem.split(".")[-1]
        if not re.fullmatch(r"v[1-9]\d*", version):
            raise ValueError(f"Bad assumption version {version}")
        if directory == SPECS:
            verify_pin(directory, path.name, PINS[path.name])
        for key, definition in read(path).items():
            kind, text = definition
            name = f"{key}.{version}"
            if (not re.fullmatch("[a-z][a-z0-9-]*", key) or name in terms
                    or kind not in {"law", "apparatus", "calibration", "fit", "criterion",
                                    "limit", "exception", "initial"} or not text.strip()):
                raise ValueError(f"Invalid assumption {key}")
            terms[name] = definition
    return terms


def matrix(assumptions):
    data = read(verify_pin(SPECS, "matrix.v1.json", PINS["matrix.v1.json"]))
    by_case = {}
    for term, link in data["links"].items():
        ids = link["cases"]
        if (term not in assumptions or not link["reason"].strip() or not ids
                or len(ids) != len(set(ids))):
            raise ValueError(f"Invalid measurement link {term}")
        for key in ids:
            by_case.setdefault(key, {})[term] = link["reason"]
    return by_case, data["reference_only"]


def definition_paths(terms):
    return {"simulator/lab/specs/assumptions."+term.split(".")[-1]+".json" for term in terms}


def verify_sources(root, pins, issued=None, required=()):
    """Hash retired Python sources in place. Never extract or import archive members."""
    live = dict(pins)
    if issued is not None:
        with ZipFile(issued) as archive:
            for entry in archive.infolist():
                if entry.is_dir() and entry.file_size == 0:
                    continue
                name = entry.filename
                if name not in live or name in required or not name.endswith(".py"):
                    raise ValueError(f"Unexpected or duplicate issued source {name}")
                if sha256(archive.read(entry)).hexdigest() != live.pop(name):
                    raise ValueError(f"Changed issued source {name}")
    for name, digest in live.items():
        verify_pin(root, name, digest)
    return pins.keys() - live.keys()


def ordered(graph):
    """Parents before downstream uses. Fail on missing vertices and cycles."""
    done = []
    while len(done) < len(graph):
        ready = sorted(k for k, deps in graph.items() if k not in done and set(deps) <= set(done))
        if not ready:
            raise ValueError(f"Unresolved dependencies {sorted(set(graph) - set(done))}")
        done.extend(ready)
    return done


@dataclass(frozen=True)
class Study:
    spec: dict
    record: dict
    paths: frozenset[str]
    terms: frozenset[str]

    @property
    def id(self):
        return self.spec["id"]

    def describe(self):
        spec = self.spec
        return dict(id=self.id, kind=spec["kind"], mode=spec["mode"], scope=spec["scope"],
                    protocol=spec["protocol"], forecast=read(ROOT/spec["receipt"])["after"],
                    assumptions=sorted(self.terms), requires=spec["requires"],
                    archive=spec["archive"], sha256=spec["sha256"],
                    publication=spec["publication"], sources=sorted(self.paths),
                    study=spec["study"])


@dataclass(frozen=True)
class Catalogue:
    studies: dict[str, Study]
    assumptions: dict[str, list[str]]
    measurements: dict[str, dict[str, str]]

    def impact(self, changes):
        pending = {c if versioned(c) not in self.assumptions else versioned(c) for c in changes}
        requested = pending.copy()
        selected = {}
        for name, item in self.studies.items():
            direct = requested & (item.paths | item.terms | {name})
            pending -= direct
            parents = set(item.spec["requires"]) & selected.keys()
            if parents or direct:
                selected[name] = sorted(direct | parents)
        measurements = {}
        for case, links in self.measurements.items():
            direct = requested & (links.keys() | {case, MATRIX} | definition_paths(links))
            if direct:
                measurements[case] = sorted(direct)
                pending -= direct
        affected = [self.studies[name].spec for name in selected]
        return dict(experiments=list(selected), reasons=selected, measurements=measurements,
                    archives=[s["archive"] for s in affected],
                    studies=[s["study"] for s in affected],
                    publications=sorted({s["publication"] for s in affected}),
                    unmapped=sorted(pending))


def load(*, verify=True):
    assumptions = definitions()
    measurements, _ = matrix(assumptions)
    baseline = read(SPECS/"register.json")
    if verify:
        verify_pin(ROOT, baseline["table"], baseline["sha256"])
        for field in ("priorities", "reports", "case_reports", "source_labels"):
            verify_pin(ROOT, baseline[field], baseline[field + "_sha256"])
        contained(ROOT, baseline["inventory"])
    specs = {p.stem: read(p) for p in sorted(SPECS.glob("*.v*.json"))
             if not p.name.startswith(("assumptions.", "matrix."))}
    studies = {}
    for key in ordered({k: s["requires"] for k, s in specs.items()}):
        s = specs[key]
        if (key != s["id"] or not re.fullmatch(r"[a-z][a-z0-9-]*\.v[1-9]\d*", key)
                or key.split(".")[0] != s["study"] or not s["scope"]
                or s["kind"] not in ("measurement", "mathematical")
                or s["mode"] not in ("continuum", "archive", "supplement")):
            raise ValueError(f"Invalid experiment {key}")
        terms = set(map(versioned, s["assumptions"]))
        for parent in s["requires"]:
            terms.update(studies[parent].terms)
        for group in s.get("models", {}).values():
            terms.update(map(versioned, group))
        if not terms or not terms <= assumptions.keys():
            raise ValueError(f"Missing assumptions in {key}")
        if "models" in s and set(s["resources"]) != RESOURCES:
            raise ValueError(f"Incomplete resource inventory in {key}")
        archive = verify_pin(ROOT, s["archive"], s["sha256"])
        data = read(archive)
        pins = data["sources"]
        required = {s["protocol"], s["receipt"], *s.get("inputs", [])}
        if not required <= pins.keys():
            raise ValueError(f"Unpinned forecast or input in {key}")
        issued = f"simulator/lab/issued/{key}.zip"
        has_archive = (ROOT/issued).is_file()
        retired = set()
        if verify:
            retired = verify_sources(ROOT, pins, contained(ROOT, issued) if has_archive else None, required)
        study_path = "rip_queue/studies/" + s["study"] + ".json"
        stages = read(contained(ROOT, study_path))["stages"]
        trials = stages[0]["grid"]["part"]
        if (len(trials) != len(set(trials)) or set(trials) != data["results"].keys()
                or len(trials) != len(data["inputs"])):
            raise ValueError(f"Trial or receipt coverage differs in {key}")
        flags = {part: row["flags"] for part, row in data["results"].items() if row["flags"]}
        # A failed comparison across trials belongs to the reduction. Preserve
        # its exact label in both the issued study and the archived summary.
        review = data["audit"]["flags"]
        if review:
            flags["review"] = review
        if flags != data["flags"] or review != s.get("expected_review_flags", []):
            raise ValueError(f"Unaccounted flags in {key}")
        paths = {study_path, s["archive"], s["publication"], *pins,
                 f"simulator/lab/specs/{key}.json", *definition_paths(terms)}
        if has_archive:
            paths.add(issued)
        for step in stages:
            paths.add("rip_queue/recipes/" + step["recipe"] + ".json")
        if verify:
            for name in paths - retired:
                contained(ROOT, name)
        paths.update({"simulator/lab/catalogue.py", "simulator/lab/experiments.py"})
        if s["study"] in CLOCK_STUDIES or s["study"] in ("present-sweep","present-origin"):
            paths.add("simulator/lab/clock_memory.py")
        elif s["study"] == "radial-exterior":
            paths.add("simulator/lab/radial.py")
        elif s["study"] == "transverse-stress":
            paths.add("simulator/lab/transverse.py")
        elif s["study"] in ("maxwell-clock", "maxwell-pitch"):
            paths.update(f"simulator/lab/{p}.py" for p in ("maxwell", "binding", "transverse"))
        elif s["study"] in ("bound-dressing", "bound-components", "interval-readout", "interval-switch"):
            paths.update(f"simulator/lab/{p}.py" for p in ("dressing", "bound", "binding", "receiver"))
        elif s["study"] in ("internal-transfer", "scale-medium", "scale-direction", "scale-doublet"):
            paths.update(f"simulator/lab/{p}.py" for p in ("collective", "bound", "receiver"))
        elif s["study"] in ("scale-odd", "scale-plane", "scale-arrival", "scale-wait"):
            paths.update(f"simulator/lab/{p}.py" for p in ("signals", "collective", "bound", "receiver"))
        elif s["study"] in ("scale-chain", "scale-pump", "scale-uniform", "scale-copies", "scale-transfer"):
            paths.update(f"simulator/lab/{p}.py" for p in ("shell", "collective", "bound", "receiver"))
        elif s["study"] in ("scale-cavity", "scale-recoil", "scale-flow", "scale-fringe", "scale-resolution"):
            paths.update(f"simulator/lab/{p}.py" for p in ("cavity", "collective", "bound", "receiver"))
        elif s["mode"] == "archive":
            paths.add("simulator/lab/binding.py")
            if s["study"].startswith("bound-"):
                paths.add("simulator/lab/bound.py")
            if s["study"] in ("bound-receiver", "bound-refine"):
                paths.add("simulator/lab/receiver.py")
        if s["mode"] == "continuum":
            paths.update(f"simulator/lab/{m}.py" for m in
                         ("contracts", "models", "solvers", "observation", "references", "ions", "validation"))
        studies[key] = Study(s, data, frozenset(paths), frozenset(terms))
    if not studies:
        raise ValueError("Empty experiment catalogue")
    return Catalogue(studies, assumptions, measurements)
