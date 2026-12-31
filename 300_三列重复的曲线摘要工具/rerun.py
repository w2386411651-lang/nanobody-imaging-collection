"""Run the full protocol in a fresh temporary directory. Python 3.12, SciPy, NumPy."""
from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
from subprocess import run
from shutil import copy2
from concurrent.futures import ThreadPoolExecutor
import sys,os,json
assert __debug__
out=sorted([p for p in [*Path('.').glob('*.json'),*Path('.').glob('*.csv')]if p.name!='run_check.json'])
assert len(out)==22
def digest(p):return sha256(p.read_bytes()).hexdigest()
Path('tmp').mkdir(exist_ok=True)
with TemporaryDirectory(dir=Path.cwd()/'tmp')as temp:
 p=Path(temp);(p/'source').mkdir()
 for src in [*Path('.').glob('*.py'),*Path('source').glob('*.xlsx')]:copy2(src,p/src)
 env=os.environ.copy()
 env['PYTHONPATH']=str(Path('../../.research-deps').resolve())+os.pathsep+env.get('PYTHONPATH','')
 env['PYTHONIOENCODING']='utf-8'
 env['OPENBLAS_NUM_THREADS']='1'
 def batch(names):
  for n in names.split():
   print(n,flush=True)
   run([sys.executable,'-B',n+'.py'],cwd=p,env=env,check=True)
 batch('reader external')
 with ThreadPoolExecutor(3)as pool:
  list(pool.map(batch,['restore','seeds','branches']))
 with ThreadPoolExecutor(3)as pool:
  list(pool.map(batch,['campaign','wide','branch_bounds']))
 with ThreadPoolExecutor(2)as pool:
  list(pool.map(batch,['diagnosis','validate']))
 mismatch=[]
 for q in out:
  if digest(q)!=digest(p/q):mismatch.append(q.as_posix())
 assert not mismatch,mismatch
 print('verified',len(out))
 a=dict(full=True,python=sys.version.split()[0],outputs={q.as_posix():digest(q)for q in out})
 Path('run_check.json').write_bytes((json.dumps(a,indent=1)+'\n').encode())
