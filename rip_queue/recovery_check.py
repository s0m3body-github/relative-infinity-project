"""Infrastructure checks run in the same scheduled numerical environment."""
import io
import sys
import unittest
from .science import evidence,verdict


def main():
    name=sys.argv[1]
    suite=unittest.defaultTestLoader.loadTestsFromName("rip_queue.test_"+name)
    stream=io.StringIO()
    result=unittest.TextTestRunner(stream=stream,verbosity=2).run(suite)
    report=stream.getvalue()
    evidence("checks",dict(name=name,tests=result.testsRun,skipped=len(result.skipped),log=report))
    if not result.wasSuccessful() or result.testsRun==0:
        raise AssertionError(report)
    verdict("pass" if not result.skipped else "diagnostic")


if __name__=="__main__":
    main()
