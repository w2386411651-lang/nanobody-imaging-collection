"""Complete numerical replay. Optional argument: path to original source files."""
from pathlib import Path
from hashlib import sha256
import os,sys,tempfile,json,shutil,subprocess,concurrent.futures
assert __debug__
def checksum(p):return sha256(p.read_bytes()).hexdigest()
here=Path.cwd()
base=Path('tmp');base.mkdir(exist_ok=True)
p=Path(tempfile.mkdtemp(prefix='replay-',dir=base)).resolve()
(p/'source').mkdir()
print('Working:',p,flush=True)
for f in here.glob('*.py'):shutil.copyfile(f,p/f.name)
env=os.environ.copy()
env['PYTHONPATH']=str(Path('../../.research-deps').resolve())+os.pathsep+env.get('PYTHONPATH','')
env['PYTHONIOENCODING']='utf-8'
def run(name,*args):
 print(name,flush=True)
 c=subprocess.run([sys.executable,'-B',name+'.py',*map(str,args)],cwd=p,env=env,capture_output=True)
 if c.returncode:raise RuntimeError(c.stderr.decode('utf8','replace')[-1500:])
def pipeline(names):
 for n in names.split():run(n)
sources=sorted(here.glob('source/*'))
if len(sys.argv)>1:
 root=Path(sys.argv[1]).resolve()
 run('extract',root)
 fp=root/'nanomelt_fitted_results.pkl'
 run('grid_data',fp if fp.exists()else root/'fitted.bin')
 run('linkage',root)
else:
 for s in sources:shutil.copyfile(s,p/'source'/s.name)
assert all(checksum(s)==checksum(p/'source'/s.name)for s in sources)
out=sorted([v for v in [*here.glob('*.csv'),*here.glob('*.json')]if v.name!='run_check.json'])
assert len(out)==18
pipeline('spread paired')
with concurrent.futures.ThreadPoolExecutor(max_workers=4)as pool:
 list(pool.map(pipeline,['single freedom','temperature stress','direct','repeat']))
pipeline('transfer summarize verify')
mismatch=[v.name for v in out if checksum(p/v.name)!=checksum(v)]
assert not mismatch,mismatch
result=dict(python=sys.version.split()[0],full_source_replay=len(sys.argv)>1,inputs={s.relative_to(here).as_posix():checksum(s)for s in sources},outputs={v.name:checksum(v)for v in out})
(p/'run_check.json').write_bytes((json.dumps(result,indent=1)+'\n').encode())
if result['full_source_replay']:shutil.copyfile(p/'run_check.json',here/'run_check.json')
print('Compared',len(out),'outputs &',len(sources),'inputs. All checks passed.')
