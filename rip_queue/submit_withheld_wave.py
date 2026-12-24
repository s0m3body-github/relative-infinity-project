"""Submit or replenish a finite hydrogen campaign at the Brain queue coordinator."""

import argparse
from itertools import product
import json
from pathlib import Path
import time

from . import catalog
from .data import save
from .store import Store

FIT = "hydrogen-withheld-wave"
KEYS = ("panel", "group", "family", "law", "cap")
# Counts include the short pilot. Give the 8- and 11-dimensional searches
# further independent scrambles after the matched 3- and 4-dimensional controls.
MAX_SHARDS = {"singlet-p": 3, "triplet-p": 3, "singlet-p-d": 7,
              "fixed-singlet-p": 512, "all": 512}
BACKLOG = 270


class Campaign:
    def __init__(self, revision):
        self.db = Store(catalog.STATE/"queue.sqlite")
        self.revision = catalog.revision(revision)
        fields = catalog.recipes(self.revision)[FIT]["parameters"]
        self.groups = [dict(zip(KEYS, v, strict=True))
                       for v in product(*(fields[k]["choices"] for k in KEYS))]

    def request(self, group, index, after=None):
        recipe = FIT if after is None else FIT+"-score"
        params = dict(group, **{"shard" if after is None else "count": index})
        body = dict(recipe=recipe,revision=self.revision,parameters=params)
        if after is not None:
            body["after"] = after
        key = "/".join([recipe, self.revision, *(group[k] for k in KEYS), str(index)])
        return key,body

    def enqueue(self, key, body):
        existing = self.db.submission(key, body)
        if existing:
            return existing
        plan = catalog.plan(body["recipe"],self.revision,body["parameters"])
        if "after" in body:
            plan["after"] = body["after"]
        return self.db.submit(plan,key,body)

    def score(self, group, count):
        ids = [self.db.submission(*self.request(group,i)) for i in range(count)]
        if None in ids:
            raise ValueError(f"Missing fits for {group}")
        return self.enqueue(*self.request(group,count,ids))

    def submit(self, start, stop, score):
        for index in range(start, stop):
            for group in self.groups:
                self.enqueue(*self.request(group,index))
            print(f"Recorded shard {index} on {len(self.groups)} preparations",flush=True)
        if score:
            for group in self.groups:
                self.score(group,stop)

    def waiting(self):
        with self.db.connection() as c:
            return c.execute("""SELECT count(*) FROM runs WHERE status='queued'
                AND json_extract(plan,'$.revision')=? AND json_extract(plan,'$.recipe')=?""",
                (self.revision,FIT)).fetchone()[0]

    def maintain(self, end, folder):
        folder.mkdir(exist_ok=True,parents=True)
        path = folder/"state.json"
        state = json.loads(path.read_bytes()) if path.exists() else dict(
            revision=self.revision,end=end,shards=0,finished=False)
        if (state["revision"],state["end"]) != (self.revision,end):
            raise ValueError("This directory already has another campaign")
        while not state["finished"]:
            index = state["shards"]
            done = time.time() >= end or index >= max(MAX_SHARDS.values())
            if done:
                if index:
                    summaries = {"/".join(g[k] for k in KEYS):self.score(g,min(index,MAX_SHARDS[g["family"]]))
                                 for g in self.groups}
                    save(folder/"summaries.json",summaries)
                state["finished"] = True
            elif index < 2 or (self.waiting() < min(BACKLOG, max(32, (end-time.time())/60))
                               and not self.db.control()["paused"]):
                for group in self.groups:
                    limit = MAX_SHARDS[group["family"]]
                    if index < limit:
                        self.enqueue(*self.request(group,index))
                        if index+1 == limit:
                            self.score(group,limit)
                state["shards"] += 1
                print(f"Recorded wave {index}; queued fits {self.waiting()}",flush=True)
            else:
                time.sleep(min(60,max(0,end-time.time())))
                continue
            save(path,state)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("revision")
    sub = parser.add_subparsers(dest="action",required=True)
    once = sub.add_parser("submit")
    once.add_argument("start",type=int)
    once.add_argument("stop",type=int)
    once.add_argument("--score",action="store_true")
    maintain = sub.add_parser("maintain")
    maintain.add_argument("end",type=int,help="UTC Unix time when replenishment ends")
    maintain.add_argument("folder",type=Path)
    args = parser.parse_args()
    campaign = Campaign(args.revision)
    if args.action == "maintain":
        campaign.maintain(args.end,args.folder)
    else:
        if not 0 <= args.start < args.stop <= 512:
            parser.error("Choose an increasing shard range within 0..512")
        campaign.submit(args.start,args.stop,args.score)
