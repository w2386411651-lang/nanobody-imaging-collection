"""Recompute every JSON, CSV and HTML file in a disposable copy, from both original workbooks."""
from pathlib import Path
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import os,sys,subprocess,json
def main():
 root=Path(__file__).resolve().parent
 os.chdir(root)
 files={p.as_posix():p.read_bytes()for p in [*Path('.').glob('*.py'),Path('layout.html'),*Path('source').glob('*.xlsx')]}
 with TemporaryDirectory(dir=root)as td:
  t=Path(td);(t/'source').mkdir()
  for name,b in files.items():(t/name).write_bytes(b)
  env=os.environ.copy()
  deps=Path('../../.research-deps').resolve()
  if deps.is_dir():env['PYTHONPATH']=str(deps)+os.pathsep+env.get('PYTHONPATH','')
  def cmd(s):
   proc=subprocess.run([sys.executable,'-B',*s.split()],cwd=t,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
   if proc.returncode:raise RuntimeError((s,proc.stdout[-250:],proc.stderr[-750:]))
   print(s,'OK',flush=True)
  def group(steps):
   with ThreadPoolExecutor(max_workers=3)as pool:list(pool.map(cmd,steps))
  (t/'make_input.py').write_bytes(b"from read_main import *\nPath('source/published.json').write_bytes((json.dumps(extract(locate())[0],indent=1)+'\\n').encode())\n")
  group(['make_input.py','read_extra.py','sharp.py'])
  group(['read_main.py','scores.py','metric.py','drop.py','stress.py'])
  group(['align.py','verify_metric.py','widen.py','verify_rows.py','background.py','verify_scores.py --report score_audit.json'])
  group(['diagnostic.py','panels.py','verify_widen.py','verify_align.py --report align_audit.json --tamper-test'])
  group(['verify_extra.py','panel_alignments.py'])
  cmd('build.py')
  outputs=[*Path('.').glob('*.json'),*Path('.').glob('*.csv'),Path('index.html'),*Path('source').glob('*.json')]
  for p in outputs:
   if (t/p).read_bytes()!=p.read_bytes():raise ValueError(p)
  print('fresh rebuild success',len(outputs))
  logs={p.as_posix():sha256(p.read_bytes()).hexdigest()for p in outputs}
  logs.update({p:sha256(s).hexdigest()for p,s in files.items()})
  if '--log' in sys.argv:
   Path('tmp').mkdir(exist_ok=True)
   Path('tmp/checked.txt').write_text(json.dumps(logs),encoding='utf8')
if __name__=='__main__':main()
