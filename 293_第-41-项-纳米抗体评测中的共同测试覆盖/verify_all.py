"""Validate in an extracted private copy. Existing CSVs are not overwritten."""
from pathlib import Path
from tempfile import TemporaryDirectory
import shutil,csv,runpy,os,sys,contextlib,math
if not __debug__:raise RuntimeError("Enable assertions")
if __name__=='__main__':
 original=Path.cwd()
 with TemporaryDirectory(dir=original)as d:
  tmp=Path(d)
  shutil.copytree('source',tmp/'source')
  for f in original.glob('*.py'):shutil.copyfile(f,tmp/f.name)
  os.chdir(tmp);sys.path.insert(0,str(tmp))
  try:
   for name in ['cover','protect','relax','simulate','history','post','verify_design','check_plans','check_history','overlap']:
    print(name,flush=True)
    with open(tmp/'last.log','w',encoding='utf8')as log,contextlib.redirect_stdout(log):
     runpy.run_path(name+'.py',run_name='__main__')
   for f in sorted(original.glob('*.csv')):
    if f.read_bytes()!=(tmp/f.name).read_bytes():
     def numeric(a,b):
      if a==b:return True
      return math.isclose(float(a),float(b),abs_tol=1e-11,rel_tol=2e-13)
     def read(p):
      with p.open(encoding='utf-8-sig',newline='')as s:return list(csv.reader(s))
     for i,(x,y) in enumerate(zip(read(f),read(tmp/f.name),strict=True)):
      assert all(numeric(a,b)for a,b in zip(x,y,strict=True)),(f.name,i)
    print('ok',f.name)
  finally:os.chdir(original)
 print('Full replay passed.')
