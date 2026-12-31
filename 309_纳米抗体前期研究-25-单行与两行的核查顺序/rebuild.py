"""Rebuild all mathematical evidence from four new books and the frozen thirteen-series source file.
The default run checks the existing proofs. --full also reruns all numerical searches in a temporary copy."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json,os,subprocess,sys,hashlib,shutil
ROOT=Path(__file__).resolve().parent
def run(dst,cmd):
 env=os.environ.copy()
 deps=ROOT.parent.parent/'.research-deps'
 if deps.is_dir():env['PYTHONPATH']=str(deps)+os.pathsep+env.get('PYTHONPATH','')
 env['PYTHONUTF8']='1'
 res=subprocess.run([sys.executable,'-B',*cmd.split()],cwd=dst,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
 if res.returncode:raise RuntimeError((cmd,res.stdout[-800:],res.stderr[-1050:]))
 print('OK',cmd,flush=True)
def main():
 os.chdir(ROOT);full='--full'in sys.argv
 with TemporaryDirectory(dir=ROOT)as tmp:
  dst=Path(tmp);(dst/'source').mkdir()
  for p in [*ROOT.glob('*.py'),*Path('source').glob('*.xlsx'),Path('source/earlier.json')]:
   shutil.copyfile(p,dst/p.resolve().relative_to(ROOT))
  for cmd in ['read_cftr.py','journal_read.py','shen_read.py','repo_read.py','journal_check.py','check_data.py']:run(dst,cmd)
  if full:
   for series in ('main/raw','main/mean','main/base','extra/raw','old/raw','journal/raw','shen/raw','repo/raw'):
    run(dst,'engine.py '+series)
   for cmd in ('refine.py','fix.py','tighten.py','resolution.py --construct'):run(dst,cmd)
  else:
   shutil.copytree('proof',dst/'proof')
   for n in ['estimates','rounding_proof','repairs','refined']:shutil.copyfile(n+'.json',dst/(n+'.json'))
  run(dst,'audit.py');run(dst,'resolution.py')
  results={}
  for p in sorted(dst.rglob('*.json')):
   name=p.relative_to(dst).as_posix()
   if json.loads(p.read_bytes())!=json.loads(Path(name).read_bytes()): raise ValueError('rebuild mismatch '+name)
   results[name]=hashlib.sha256(p.read_bytes()).hexdigest()
  print('same content',len(results),flush=True)
  if '--record'in sys.argv:
   Path('run_check.json').write_bytes((json.dumps(dict(full=full,outputs=results),indent=1)+'\n').encode())
if __name__=='__main__':main()
