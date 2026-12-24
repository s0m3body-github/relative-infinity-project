"""More precision, identical dynamics. Keep the 32-bit choices fixed for transfer."""
import sys
import unittest
from . import ledger, potential, perturb, splitphase, adjudicate
from rip_queue.science import evidence, verdict

MODELS = {m.CONFIG['name']:m.CONFIG for m in (ledger,potential,perturb,splitphase)}
BUDGETS = (36,40,44)
DEPTHS = (6,12,18,22,26)


def config(name):
    return dict(MODELS[name],depths=DEPTHS,bits=BUDGETS)


def original_windows(data):
    return dict(data,rows={k:v for k,v in data['rows'].items() if k.split('/')[1]!='26'})


def assess(name, result):
    frozen='balanced' if name in ('perturb','splitphase') else 'paired'
    previous=adjudicate.clocks(original_windows(result))
    expanded=adjudicate.clocks(result)
    outcomes={}
    for bits,group in expanded.items():
        if group['choice']!=previous[bits]['choice']:
            raise ValueError('reserved depth affected training')
        def passes(w):
            return (w['score']<=.01 and w['norm']<=.01 and not w['invalid']
                    and not any(w['nonpositive'].values()))
        rows=group['all_rules'][frozen]
        if set(rows)!=set(('train','mass','weak18','weak22','weak26')):
            raise ValueError('window coverage')
        outcomes[bits]=dict(fixed_primary=all(passes(v) for k,v in rows.items() if k!='weak26'),
            fixed_extended=all(map(passes,rows.values())),fixed=rows,
            refit_choice=group['choice'],refit_primary=previous[bits]['transfer'],
            refit_extended=group['transfer'])
    return dict(model=name,rule=frozen,outcomes=outcomes,details=expanded)


def main(name,args):
    cfg=config(name)
    if args==['score']:
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents('capacity-depth-'+name)
        results=ledger.reduce(packets,cfg)
        evidence('depth',dict(assess(name,results),inputs=hashes,readings=results))
    else:
        if not args:
            from . import test_depth
            suite=unittest.defaultTestLoader.loadTestsFromModule(test_depth)
            if not unittest.TextTestRunner().run(suite).wasSuccessful():
                raise AssertionError('depth controls')
            for key in MODELS:
                evidence(key,ledger.trial(300,26,'compensated',44,2,config(key)))
        else:
            mass,d,law,bits,shard=args
            evidence('ledger',ledger.trial(int(mass),int(d),law,int(bits),int(shard),cfg))
    verdict('diagnostic')


if __name__=='__main__':
    main(sys.argv[1],sys.argv[2:])
