"""Test a clean copy of Hidden Phase plus the last archived public tree on queue hosts."""
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
from rip_queue.science import evidence, verdict, work
from ....shear.summarize import collect

STAGE = Path('repo/publication/drafts/hidden-phase')
BASE = Path('repo/publication/editions/2026-12-20.1-final.tar.gz')
DIGEST = '567876644cac20b139f99f9be2b602a86e42a5731ef74f5d1762139cafd83c3b'
GRID = {'mode':['nodes','endpoints','precision','figures','tree','suite']}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def manifest(root):
    return {f.name:digest(f) for f in sorted(root.iterdir()) if f.is_file()}


def command(root,*args):
    result = subprocess.run([sys.executable,'-B',*args],cwd=root,text=True,
                            stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    if result.returncode:
        raise ArithmeticError(result.stdout[-1500:])
    return result.stdout


def run(mode):
    base = work()/'scratch'/'candidate'
    topic = base/'foundations'/'hidden_phase'
    if mode in ('tree','suite'):
        if digest(BASE)!=DIGEST:
            raise ValueError('baseline mismatch')
        base.mkdir(exist_ok=True,parents=True)
        with tarfile.open(BASE) as tar:
            tar.extractall(base,filter='data')
        if topic.exists():
            raise ValueError('unexpected prior article')
        root = base/'README.md'
        text = root.read_text()
        anchor = '## The clock and the shadow'
        insert = Path(__file__).with_name('introduction.md').read_text()
        if text.count(anchor)!=1:
            raise ValueError('unexpected introduction')
        root.write_text(text.replace(anchor,insert.rstrip()+'\n\n'+anchor))
    topic.mkdir(exist_ok=False,parents=True)
    for name in manifest(STAGE):
        shutil.copyfile(STAGE/name,topic/name)
    if manifest(topic)!=manifest(STAGE):
        raise ArithmeticError('staging mismatch')
    def read(name):
        return json.loads((topic/name).read_text())
    if mode=='tree':
        errors = []
        for f in base.rglob('*.md'):
            for ref in re.findall(r'\]\(([^)\s]+)\)', f.read_text()):
                ref = ref.strip('<>')
                if ref.startswith(('https://','http://','#','mailto:')):
                    continue
                target = (f.parent/ref.partition('#')[0]).resolve()
                if not target.is_relative_to(base.resolve()) or not target.exists():
                    errors.append([str(f.relative_to(base)),ref])
        for doc in ('Hidden-Phase.pdf','Contour-Certificate.pdf'):
            pdf = (topic/doc).read_bytes()
            if not pdf.startswith(b'%PDF-') or not pdf.rstrip().endswith(b'%%EOF') or b'file:///' in pdf:
                errors.append(['pdf',doc])
        result = dict(errors=errors[:12],intro=digest(base/'README.md'),baseline=DIGEST)
        ok = not errors
    elif mode=='suite':
        text = command(base,'-m','unittest','discover','-s','simulator','-t','.')
        ok = 'Ran 79 tests' in text and 'OK' in text
        result = dict(log=text[-1000:],baseline=DIGEST)
    elif mode=='figures':
        text = command(topic,'-S','figures.py')
        ok = text.splitlines()==['Reproduced spectrum','Reproduced aperture']
        result = dict(log=text)
    elif mode=='nodes':
        result = json.loads(command(topic,'-I','-S','verify.py'))
        ref = read('replay.json')
        ok = (result['verified'] and result['regenerated']==1659 and
              result=={k:v for k,v in ref.items() if k!='source'} and digest(topic/'verify.py')==ref['source'])
    elif mode=='endpoints':
        result = json.loads(command(topic,'-I','-S','endpoints.py','--check','endpoints.csv'))
        ok = result==read('endpoints.json') and result['verified'] and result['same_minima']
    elif mode=='precision':
        result = json.loads(command(topic,'-S','precision.py'))
        ok = result==read('precision.json') and result['verified']
    else:
        raise ValueError(mode)
    return dict(parameters=dict(mode=mode),manifest=manifest(topic),result=result,ok=ok)


def score():
    reference = manifest(STAGE)
    rows,hashes = collect('recurring-hidden-release-run',GRID,lambda r:r['manifest']==reference)
    return dict(manifest=reference,inputs=hashes,baseline=DIGEST,
                results={key:r['result'] for (key,),r in rows.items()},
                passes={key:r['ok'] for (key,),r in rows.items()},ok=all(r['ok'] for r in rows.values()))


if __name__=='__main__':
    data = run(sys.argv[1]) if len(sys.argv)>1 else score()
    evidence('reading' if len(sys.argv)>1 else 'summary',data)
    verdict('pass' if data['ok'] else 'gap')
