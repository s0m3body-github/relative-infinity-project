"""Queue adapter and automatic comparison of conditional crossing predictions."""
import io
from itertools import product
import sys
import unittest

from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from repo.publication.run_clock import launch
from . import laws,links


def review():
    packets,hashes = parents(("support-link","support-link-tests"))
    expected = {(law,degree,mode) for law,degree,mode in
                product(laws.NAMES,links.DEGREES,links.MEMORY)
                if laws.pieces(law)[1] or degree=="six" and mode in ("fresh","private")}
    rows = {}
    checks = []
    for params,files in packets:
        if not params:
            checks.append(files["link-tests.json"])
            continue
        row = files["passage.json"]
        key = tuple(params[k] for k in ("law","degree","mode"))
        if key!=tuple(row[k] for k in ("law","degree","mode")) or key not in expected:
            raise ValueError("unexpected link experiment")
        if key in rows:
            raise ValueError("duplicate link experiment")
        sample = row["trials"]
        ray = row["points"]["ray"]
        if ray["available"]!=row["scope"]["through_ray"]:
            raise ValueError("probability domain disagrees with ray")
        rows[key] = dict(possible=row["scope"]["through_ray"],
                         covariance_allows=row["scope"]["covariance_allows_ray"],
                         clear_limit=row["scope"]["cutoff_below_1999999"],
                         required=row["scope"]["required_correlation"],
                         delay_at_ray=ray.get("forward_minus_back"),
                         speed_ratio=ray.get("local_speed_ratio"),
                         eclipses=row["weak"]["eclipses"],slope=row["weak"]["slope"],
                         slope_error=row["weak"]["error"],
                         time_origin=row["sampled_at"],
                         max_abs_z=max(abs(x["z_score"]) for x in sample.values()),
                         trials=sum(x["count"] for x in sample.values()))
    if set(rows)!=expected or len(checks)!=1 or checks[0]["tests"]!=4:
        raise ValueError("incomplete link evidence")
    summaries = {"/".join(key):v for key,v in sorted(rows.items())}
    issues = [key for key,v in summaries.items() if v["max_abs_z"]>5 or v["slope_error"]>2e-6]
    evidence("links",dict(inputs=hashes,grid=summaries,flags=issues,
                          total_trials=sum(v["trials"] for v in rows.values()),
                          eclipse_input=sha(links.SUN)))
    verdict("gap" if issues else "diagnostic")


def main():
    task,*args = sys.argv[1:]
    if task=="tests":
        from . import test_links
        stream = io.StringIO()
        out = unittest.TextTestRunner(stream=stream,verbosity=2).run(
            unittest.defaultTestLoader.loadTestsFromModule(test_links))
        if not out.wasSuccessful() or out.testsRun!=4:
            raise ArithmeticError(stream.getvalue())
        old = launch("unittest","simulator.test_solar_deflection",standard=True)
        reference = launch("simulator","check","--case","solar-eclipse-deflection",
                           "--table",standard=True,accepted=(0,1))
        evidence("link-tests",dict(tests=out.testsRun,new=stream.getvalue(),old=old,
                                   reference=reference))
        verdict("pass")
    elif task=="run":
        evidence("passage",links.run(*args))
        verdict("diagnostic")
    elif task=="review":
        review()
    else:
        raise ValueError(task)


if __name__=="__main__":
    main()
