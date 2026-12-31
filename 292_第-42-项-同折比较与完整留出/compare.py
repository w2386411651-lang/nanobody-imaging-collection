"""Compare locked supplemental schedules with two earlier global-coverage controls."""
from certificate import schedule
from common import *
import sys
if '--import' in sys.argv:
 base='../nanobody_foldcover_20261229/'
 for n,f,keys in [('global','folds',['new1','new2','new3']),('protected','protected','abc')]:
  save('source/'+n,'row s1 s2 s3',[(r['row'],*(r[x] for x in keys))for r in read(base+f)])
tie={tuple(map(int,r.values()))for r in read('source/equal')}
A=[(i,j)for i,j in combinations(rows,2)if not share(orig[i],orig[j])]
assert len(A)==60697
out=[]
for n in ['source/global','source/protected','fixed','complete','two','one']:
 w=schedule(n,{'two':2,'one':1}.get(n,3))
 r=sum(share(w[i],w[j])for i,j in miss)
 d=sum(share(w[i],w[j])for i,j in miss if(i,j)not in tie)
 a=sum(share(w[i],w[j])for i,j in A)
 b=sum(share(w[i],w[j])for i,j in combinations(rows,2))
 if n.startswith('source/'):
  assert b==158969
  for k,v in idx.items():
   for t in D:assert tuple(sum(w[i][t]==a for i in v)for a in D)==caps[k]
 out.append([n.split('/')[-1],len(w[1]),r,d,a,b,143783+a])
print(*out,sep='\n')
if '--import'in sys.argv:save('comparison','plan rounds added_group added_diff added_all standalone_all combined_all',out)
assert [list(x.values())for x in read('comparison')]==[list(map(str,y))for y in out]
