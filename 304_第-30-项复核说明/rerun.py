"""Recompute all data products in a new temporary directory and check byte identity.
Run in this file's directory. Use --quick for the core standard-library proof only.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
from subprocess import run
from shutil import copy2
import sys,os,json
from concurrent.futures import ThreadPoolExecutor
assert __debug__
fast='--quick'in sys.argv
out=[Path(n+'.json')for n in ('cohort','hill','shape','groups','triples','exponent','spread')]if fast else sorted([*Path('.').glob('*.csv'),*Path('source').glob('*.json'),*[p for p in Path('.').glob('*.json')if p.name!='run_check.json']])
def digest(p):return sha256(p.read_bytes()).hexdigest()
Path('tmp').mkdir(exist_ok=True)
with TemporaryDirectory(dir=Path.cwd()/'tmp')as temp:
 p=Path(temp);(p/'source').mkdir()
 for src in [*Path('.').glob('*.py'),*Path('source').glob('*.xlsx')]:
  if '48536'not in src.name and src.name!='exact.py':copy2(src,p/src)
 env=os.environ.copy()
 env['PYTHONPATH']=str(Path('../../.research-deps').resolve())+os.pathsep+env.get('PYTHONPATH','')
 env['PYTHONIOENCODING']='utf-8'
 env['OPENBLAS_NUM_THREADS']='1'
 def batch(names):
  for n in names.split():
   print(n,flush=True)
   run([sys.executable,'-B',n+'.py'],cwd=p,env=env,check=True)
 if fast:
  batch('cohort hill shape triples exponent spread')
  run([sys.executable,'-B','verify.py','--core'],cwd=p,env=env,check=True)
 else:
  with ThreadPoolExecutor(3)as pool:
   batch('cohort')
   list(pool.map(batch,['hill','shape','alt_hill']))
   list(pool.map(batch,['triples exponent spread source_check','verify']))
 for q in out:assert digest(q)==digest(p/q),q
 print('verified',len(out))
 if not fast:
  a=dict(full=True,python=sys.version.split()[0],outputs={q.as_posix():digest(q)for q in out})
  Path('run_check.json').write_bytes((json.dumps(a,indent=1)+'\n').encode())
