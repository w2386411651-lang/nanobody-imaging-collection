"""Full campaign. Every unpruned cell is retained, including all budget-limited runs."""
import os
for name in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[name]='1'
from globalfit import *
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
from pathlib import Path
from functools import cache
@cache
def fixtures():return data(),get('seeds')
PRECS=['common','raw',8,12,16]
def single(pair):
 k,bits=pair;P,seeds=fixtures();R=P[k]
 m=make(R,bits);seed=seeds[k]['common'if bits=='common'else'file']
 threshold=.001 if bits==8 else .00020
 if k=='X8':threshold={'common':2e-7,'raw':2e-7,8:.00005,12:.000005,16:.0000005}[bits]
 d=solve(m,seed,tol=threshold,maxnodes=42000)
 m.grid.cache_clear()
 return k+' '+str(bits),d
def tables(results):
 rows=[]
 for k in data():
  for b in PRECS:
   t=results[k+' '+str(b)]
   l,r=t['K'];passed=bool(l and r and r/l<=1.01)
   rows.append([k,'second'if k.startswith('X')else'prior',str(b),l,r if r else 'unbounded',r/l if l and r else '',*t['h'],int(t['positive']),int(t['cap']),int(passed),t['nodes']])
 for b in PRECS:
  sub=[r for r in rows if r[2]==str(b)]
  print(b,'passed',sum(v[-2]for v in sub),'capped',sum(v[-3]for v in sub),'pos',sum(v[-4]for v in sub),'faces',sum(v[6]==v[7]for v in sub),flush=True)
  print('not certified',[(v[0],round(v[5],4)if v[5]else None)for v in sub if not v[-2]],flush=True)
 write('certificates','key batch mode Klow Khigh ratio hlow hhigh pos cap one_percent nodes',rows)
 dump('certificates',results)
if __name__=='__main__':
 items=[(k,b)for k in data()for b in PRECS]
 with ProcessPoolExecutor(max_workers=8)as pool:
  res={}
  for i,(name,ans)in enumerate(pool.map(single,items)):
   res[name]=ans
   if name.startswith('X8 ')or (i+1)%30==0:print('finished',i+1,name,ans['K'],ans['h'],flush=True)
 tables(res)
