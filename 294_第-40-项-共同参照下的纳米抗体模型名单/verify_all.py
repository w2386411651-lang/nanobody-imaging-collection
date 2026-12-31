"""End-to-end verification. Run in extracted directory with NumPy and JDK 8+."""
import os,sys,subprocess,csv,runpy,contextlib
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copyfile
if not __debug__:raise RuntimeError('Assertions required')
def read(f):
 with open(f+'.csv',encoding='utf-8-sig',newline='')as s:return list(csv.reader(s))
def call(*args):
 print(*args,flush=True)
 subprocess.run(args,check=True)
def runscript(f):
 print(f,flush=True)
 runpy.run_path(f+'.py',run_name='__main__')
if __name__=='__main__':
 import base
 sys.path.insert(0,str(Path.cwd()))
 # Isolate all regenerated files from supplied tables.
 with TemporaryDirectory(dir='.')as td:
  old=Path.cwd().resolve()
  os.chdir(td)
  try:
   Path('tmp').mkdir()
   Path('source').mkdir()
   for name in ['base.py','Joint.java','Verify.java','source/numbers.json.gz','source/limits47.csv','source/limits53.csv','frontier.csv']:
    copyfile(old/name,name)
   for name in ['independent','check_witness','prepare','collect','shortlist','export']:
    copyfile(old/(name+'.py'),name+'.py')
   runscript('independent')
   for k in [47,53]:
    base.run(k)
    f='limits%d'%k
    assert read(f)==read('source/'+f)
   call('javac','-encoding','UTF-8','-d','tmp','Joint.java','Verify.java')
   runscript('prepare')
   runscript('check_witness')
   assert read('witness_pairs')==read(str(old/'witness_pairs'))
   runscript('export')
   cases=[m+str(k)for k in [47,53] for m in ['rho','gap','mae']]
   call('java','-Xmx1g','-cp','tmp','Verify',*['tmp/'+m+'.coef'for m in cases])
   cmd=['java','-Xmx1g','-cp','tmp','Joint']
   call(*cmd,'solve','6',*cases,*[m[:-2]+'lo'+m[-2:]for m in cases])
   call(*cmd,'check','6',*cases)
   runscript('collect')
   runscript('check_witness')
   runscript('shortlist')
   # Equivalent solutions can yield different masks.
   for f,n in [('frontier',4),('shortlist',8),('crossings',7),('cuts',16)]:
    a=read(f);b=read(str(old/f))
    assert len(a)==len(b)
    for x,y in zip(a,b,strict=True):assert x[:n]==y[:n],(x,y)
    print('reproduced',f,len(a)-1)
   print('Verification complete.')
  finally:
   os.chdir(old)
