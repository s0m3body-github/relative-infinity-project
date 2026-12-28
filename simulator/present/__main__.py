"""Explore the train, causal orders and matter from the project root."""
import argparse
import json

from .access import laboratory, screen
from .capacity import frontier, masked
from .order import contrast
from .train import Train


def main(args=None):
    cli = argparse.ArgumentParser(description=__doc__)
    tasks = cli.add_subparsers(dest="case", required=True)
    for name in ("train", "orders", "lab", "field"):
        p = tasks.add_parser(name)
        p.add_argument("--speed", type=float, default=.6, help="signed train speed in the lab")
        if name in ("train", "orders"):
            p.add_argument("--length", type=float, default=1., help="proper light-microseconds")
            p.add_argument("--hold", type=float, nargs=2, default=(.125, .125),
                           help="wall waits in microseconds after writing")
        if name == "train":
            p.add_argument("--now", type=float, help="inspection time in the nominated frame")
            p.add_argument("--frame", type=float, help="train speed in a plotting chart")
        if name == "lab":
            p.add_argument("--boost", type=float, default=0., help="speed of laboratory")
        if name == "field":
            p.add_argument("--matter", type=float, default=1.)
            p.add_argument("--pitch", type=int, choices=(8, 16, 32, 64), default=16,
                           help="inverse pitch")
    tasks.add_parser("capacity")
    opt = cli.parse_args(args)
    if opt.case in ("train", "orders"):
        u = Train(opt.speed, opt.length, hold=tuple(opt.hold))
        if opt.case == "orders":
            result = contrast(u)
        elif opt.now is not None:
            if opt.frame is not None:
                cli.error("choose either inspection or a chart")
            result = dict(inspector=u.inspect_all_physical_states_now(opt.now),
                          observer=u.observe(opt.now))
        else:
            result = u.chart(u.speed if opt.frame is None else opt.frame)
            result["samples"] = [u.record(s) for s in (-1, 1)]
            result["nominated_slice"] = {k: u.slice_difference(k, u.speed) for k in u.phases(0)}
    elif opt.case == "lab":
        result = dict(experiment=laboratory(opt.boost, opt.speed), lithium=screen())
    elif opt.case == "capacity":
        result = dict(grants=frontier(16), hidden=masked())
    else:
        from .receiver import challenge
        result = challenge(opt.pitch, opt.speed, opt.matter, .4)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
