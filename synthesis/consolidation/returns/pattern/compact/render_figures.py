"""Generate and validate the paper's analytic plates on the shared queue."""
from rip_queue.science import evidence, verdict
from .figures import generate

if __name__=='__main__':
    evidence('reading',generate())
    verdict('diagnostic')
