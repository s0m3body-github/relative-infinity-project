"""Frozen measurement IDs with explicit, lazy Python providers.

The table supplies output order only. A case's name selects its computation.
No import or function name is read from an external data file.
"""
from dataclasses import dataclass
from functools import lru_cache
from importlib import import_module
from math import isfinite
from types import MappingProxyType

from ..validation import historical
from . import cosmology, foundations, gravity, quantum, simulator


@dataclass(frozen=True)
class Route:
    case: str
    module: str
    function: str
    args: tuple
    keywords: tuple

    @property
    def source(self):
        return self.module.replace(".", "/") + ".py"

    def evaluate(self):
        fn = getattr(import_module(self.module), self.function)
        report = fn(*self.args, **dict(self.keywords))
        if report["case"] != self.case:
            raise ValueError(f"{self.module}.{self.function} returned the wrong case for {self.case}")
        for side in (report, report["standard"]):
            if not all(isfinite(x) for x in side["metrics"].values()):
                raise ArithmeticError(f"Unresolved metric in {self.case}")
        return report


class Registry:
    def __init__(self):
        self.by_id = {}

    def provider(self, module):
        def add(case, function, *args, **kwargs):
            if case in self.by_id:
                raise ValueError(f"Duplicate registration {case}")
            self.by_id[case] = Route(case, module, function, args, tuple(kwargs.items()))
        return add


@lru_cache(maxsize=2)
def routes(preparation):
    order = [r["case"] for r in historical(preparation)]
    registry = Registry()
    simulator.register(registry, preparation)
    for domain in (cosmology, foundations, gravity, quantum):
        domain.register(registry)
    by_id = registry.by_id
    if len(order) != len(by_id) or set(order) != by_id.keys():
        raise ValueError(f"Registration mismatch {set(order) ^ by_id.keys()}")
    return MappingProxyType({key: by_id[key] for key in order})
