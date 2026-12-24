"""Scheduler wrapper for the standalone witness check."""
from rip_queue.science import evidence, verdict
from .verify_bits import verify

if __name__=="__main__":
    evidence("reading",verify())
    verdict("diagnostic")
