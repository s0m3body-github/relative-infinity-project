"""Inventory scheduler identities, hosts and statuses without local calculations."""
from pathlib import Path
from ...motion_phase.connected_pump.links.circulation.probes.workers import snapshot

if __name__=="__main__":
    snapshot(Path(__file__).parent)
