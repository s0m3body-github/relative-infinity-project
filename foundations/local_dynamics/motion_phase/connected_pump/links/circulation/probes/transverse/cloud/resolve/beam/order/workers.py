"""Preserve actual scheduler status without computing physical results on the controller."""
from pathlib import Path
from ..workers import snapshot

if __name__=="__main__":
    snapshot(Path(__file__).parent)
