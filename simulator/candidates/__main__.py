"""Portable model comparison. Does not read the reserved measurements."""
import json

from .audit import report

if __name__ == "__main__":
    print(json.dumps(report(), indent=2, sort_keys=True, allow_nan=False))
