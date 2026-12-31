"""Certified comparison of *all* nested paths. No rounding in comparisons."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from read_cftr import dump
import json

def read(name):return json.loads(Path(name+'.json').read_bytes())
def unpack(t):return tuple(int(x)for x in t.split(',') if x)
def classify(tab,span,model):
 v={unpack(s):(F(item[model]['lo']),F(item[model]['hi'])) for s,item in tab.items()}
 def optimum(candidates):
  a,b=zip(*(v[s]for s in candidates))
  return min(a),min(b)
 def f(n):
  q=[s for s in v if len(s)==n]
  l,u=optimum(q)
  return (l,u),[s for s in q if v[s][0]<=u]
 (l1,u1),A=f(1);(l2,u2),B=f(2)
 best={s:optimum([p for p in v if len(p)==2 and s[0]in p]) for s in v if len(s)==1}
 locklo=min(best[s][0]for s in A);lockhi=max(best[s][1]for s in A)
 reg=(max(F(0),locklo-u2),max(F(0),lockhi-l2))
 hlo=min(max(F(0),v[s][0]-u1,b[0]-u2)for s,b in best.items())
 hhi=min(max(F(0),v[s][1]-l1,b[1]-l2)for s,b in best.items())
 common=all(all(s[0]in p for p in B) for s in A)
 common|=bool(all(any(s[0]in p and v[p][1]<=l2 for p in B)for s in A))
 common|=any(v[s][1]<=l1 and all(s[0]in p for p in B)for s in A)
 status='split' if hlo>0 else 'nested' if common or hhi==0 else 'open'
 if status=='nested':hhi=F(0);reg=(F(0),F(0))
 def st(p):return [str(t)for t in p]
 return dict(status=status,span=str(span),first=A,pair=B,base=st(v[()]),one=st((l1,u1)),two=st((l2,u2)),lock=st((locklo,lockhi)),penalty=st(reg),H=st((hlo,hhi)))
def calc(tag):
 data=read('proof/'+tag)
 group,mode=tag.split('_');src=read('source/'+({'main':'cftr','extra':'cftr','old':'earlier'}.get(group,group)))
 if group=='repo':
  from refine import table
  src=table(group)
 models=['mix','single']if mode=='raw'else ['mix']
 out={}
 for k,d in data.items():
  z=[F(t)for x,h,a in src[k]for t in a if t is not None]
  span=max(z)-min(z)
  out[k]={m:classify(d,span,m)for m in models}
 return out
def show(t):
 from collections import Counter
 out=calc(t)
 for m in next(iter(out.values())):
  print(t,m,Counter(v[m]['status']for v in out.values()))
  for k,d in out.items():
   v=d[m]
   if v['status']=='nested':continue
   print(k,v['status'],v['first'],v['pair'],[round(float(F(v[name][0])/F(v['span'])*100),4)for name in ('base','one','two','penalty','H')])
if __name__=='__main__':
 import sys
 for t in sys.argv[1:]:show(t)
