"""Query the shared scheduler for job identities and last assigned machines."""
from pathlib import Path
from ..motion_phase.connected_pump.links.circulation.probes.workers import snapshot

if __name__ == "__main__":
    snapshot(Path(__file__).parent)
