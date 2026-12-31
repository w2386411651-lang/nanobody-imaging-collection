"""Rebuild in a fresh temporary directory. --quick uses only the Python standard library."""
from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
from subprocess import run
from shutil import copy2
import sys,os,json
from concurrent.futures import ThreadPoolExecutor
assert __debug__
fast='--quick'in sys.argv
out=[Path(n+'.json')for n in 'panels relations examples proofs focus permutations grid margins zero'.split()]+[Path(n+'.csv')for n in 'column_audit summary_check same_shift audit'.split()]
if not fast:out+=[Path('alt_profile.json'),Path('checks.json')]
def digest(p):return sha256(p.read_bytes()).hexdigest()
Path('tmp').mkdir(exist_ok=True)
with TemporaryDirectory(dir=Path.cwd()/'tmp')as temp:
 p=Path(temp);(p/'source').mkdir()
 for src in [*Path('.').glob('*.py'),*Path('source').glob('*.xlsx'),Path('previous.json')]:
  if src.name not in {'count.py','solve.py'}:copy2(src,p/src)
 env=os.environ.copy()
 env['PYTHONPATH']=str(Path('../../.research-deps').resolve())+os.pathsep+env.get('PYTHONPATH','')
 env['PYTHONIOENCODING']='utf-8'
 env['OPENBLAS_NUM_THREADS']='1'
 def batch(names):
  for n in names.split():
   print(n,flush=True)
   run([sys.executable,'-B',n+'.py'],cwd=p,env=env,check=True)
 batch('reader examples zero')
 with ThreadPoolExecutor(4)as pool:
  list(pool.map(batch,['cert tally margin','focus','grid']+([]if fast else ['alt_profile'])))
 if not fast:batch('verify')
 for q in out:assert digest(q)==digest(p/q),q
 print('verified',len(out))
 if not fast:
  a=dict(full=True,python=sys.version.split()[0],outputs={q.as_posix():digest(q)for q in out})
  Path('run_check.json').write_bytes((json.dumps(a,indent=1)+'\n').encode())
