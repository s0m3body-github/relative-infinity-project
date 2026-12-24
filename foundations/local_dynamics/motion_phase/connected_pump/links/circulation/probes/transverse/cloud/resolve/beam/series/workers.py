"""Record actual scheduler assignments and pending work without running a calculation."""
from pathlib import Path
from ..workers import snapshot

if __name__=="__main__":
    snapshot(Path(__file__).parent)
