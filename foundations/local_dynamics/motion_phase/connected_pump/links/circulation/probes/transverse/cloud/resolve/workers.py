"""Check pinned scheduler identities and record hosts. No numerical analysis."""
from pathlib import Path
from ....workers import snapshot

if __name__=="__main__":
    snapshot(Path(__file__).parent)
