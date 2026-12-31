"""Proofs via rational direct inequalities. No routines imported from scoring or fit scripts."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from math import prod
from copy import deepcopy
import json
def read(n):return json.loads(Path(n+'.json').read_bytes())
def valid(t):
 if not t:raise ValueError("failed independent bracket check")
def blocked(rows,ix,eps):
 for nodes in combinations(ix,4):
  xs=[rows[i][0]for i in nodes]
  terms=[]
  for i in nodes:
   x,l,u=rows[i];d=prod(x-t for t in xs if x!=t)
   y=l-eps if d<0 else u+eps
   terms.append((x,y/d))
  a=sum(y for x,y in terms)
  b=2*sum(x*y for x,y in terms)
  c=sum(x*x*y for x,y in terms)
  if min(a,c)<0 or (b<0 and b*b>4*a*c):return nodes
 return None
def audit(g,src,sub,locked=False):
 rows=[(F(x),min(map(F,y)),max(map(F,y)))for x,_,y in src]
 assert len(rows)==8
 out=[]
 for depth,t in enumerate(sub,2 if locked else 0):
  lo,hi=map(F,[t['lo'],t['hi']]);a,b,k=map(F,t['curve'])
  keep=t['keep'];valid(len(set(keep))==len(keep)==8-depth and keep==sorted(keep))
  valid(0<lo<hi<lo+F(1,10**9) and k>0 and b>0 and depth==t['omit'])
  def gap(i):
   x,l,u=rows[i];f=a+b*x/(x+k)
   return max(f-u,l-f)
  valid(max(map(gap,keep))==hi and set(t['active'])<=set(keep))
  valid(all(gap(i)>lo for i in t['active']) and len(set(t['active']))==4)
  alternatives=[];n=0
  if locked:valid(3 not in keep)
  for ix in combinations(range(8),8-depth):
   if locked and 3 in ix:continue
   valid(blocked(rows,ix,lo) is not None);n+=1
   if list(ix)!=keep and not blocked(rows,ix,hi):
    alternatives.append(ix)
  valid(n==t['subsets'])
  out.append(dict(sets=n,omit=[i for i in range(8)if i not in keep],others_not_excluded=alternatives,
       bracket_pp=[float(lo),float(hi)]))
 return out
def main():
 data=read('source/published')|read('source/extra')
 sub=read('widen');valid({k:len(v)for k,v in sub.items()}=={'G1':2,'G2':1,'E1':2,'E2':3,'E3':2})
 out={g:audit(g,data[g],v)for g,v in sub.items()}
 out['retain_first_omission']=audit('E2',data['E2'],read('locked'),True)
 valid(all(not t['others_not_excluded']for v in out.values() for t in v))
 for k,v in out.items():print(k,[(t['omit'],t['others_not_excluded'])for t in v])
 for name,val in [('curve',['0','1','1']),('hi','1'),('lo','0'),('keep',[0,1,2,3,4,5,6,6]),('subsets',8)]:
  x=deepcopy(sub['G1']);x[0][name]=val
  try:audit('G1',data['G1'],x)
  except ValueError:continue
  raise RuntimeError(name)
 Path('widen_audit.json').write_bytes((json.dumps(dict(results=out,rejected_variants=5),indent=1)+'\n').encode())
if __name__=='__main__':main()
