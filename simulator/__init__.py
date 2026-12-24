"""Finite local dynamics for the Relative Infinity Project."""

# The simulator's unittest entry points reserve a slot before importing fixtures.
import sys as _sys

_main = _sys.modules.get("__main__")
_runner = getattr(getattr(_main, "__spec__", None), "name", None)
_argv = getattr(_sys, "orig_argv", ())
_invoked = _argv[_argv.index("-m") + 1 : _argv.index("-m") + 2] if "-m" in _argv else ()
if (
    _runner == "unittest.__main__"
    or (
        _invoked
        and (
            _invoked[0] in ("unittest", "simulator.measurement_tests")
            or _invoked[0].startswith("simulator.test_")
        )
    )
    or (
        _sys.argv
        and "/simulator/test_" in ("/" + _sys.argv[0])
        and _sys.argv[0].endswith(".py")
    )
):
    from .job_budget import enter as _enter

    _enter()
