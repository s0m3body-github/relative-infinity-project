"""Apply the registered clock and return tests without uncompleted field studies."""
import json
from pathlib import Path
from .adjudicate import clocks, sites
from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence, verdict


def main():
    allowed = {'ledger', 'potential', 'perturb', 'splitphase', 'tagloss'}
    spec = json.loads(Path(__file__).with_name('transfer.json').read_text())
    out, inputs = {}, {}
    for item in spec['studies']:
        name = item['name']
        if name not in allowed:
            continue
        path = Path('/parents') / (item['score'] + '.json')
        d = json.loads(path.read_bytes())
        run = d['run']
        if (run['id'] != item['score'] or run['revision'] != item['revision']
                or run['status'] != 'completed' or run['recipe'] != 'capacity-'+name+'-score'
                or not verified_steps(run, d['receipts'])):
            raise ValueError('wrong parent: ' + name)
        data = d['files']['readings.json']['data']
        if len(data['inputs']) != item['cells']:
            raise ValueError('incomplete study')
        out[name] = (sites if name == 'tagloss' else clocks)(data)
        inputs[name] = dict(id=run['id'], revision=run['revision'], sha256=sha(path))
    if set(out) != allowed:
        raise ValueError('incomplete review')
    evidence('interim', dict(studies=out, inputs=inputs))
    verdict('diagnostic')


if __name__ == '__main__':
    main()
