"""Run the simulator's normal discovery in one process and keep a compact receipt."""
import unittest
from .science import evidence, verdict


def main():
    suite = unittest.defaultTestLoader.discover("simulator", top_level_dir=".")
    result = unittest.TextTestRunner(verbosity=1).run(suite)
    evidence(
        "simulator-tests",
        dict(
            tests=result.testsRun,
            failures=[test.id() for test, _ in result.failures],
            errors=[test.id() for test, _ in result.errors],
            skipped=[(test.id(), why) for test, why in result.skipped],
            unexpected_successes=[test.id() for test in result.unexpectedSuccesses],
        ),
    )
    if not result.testsRun or not result.wasSuccessful():
        raise SystemExit(1)
    verdict("pass")


if __name__ == "__main__":
    main()
