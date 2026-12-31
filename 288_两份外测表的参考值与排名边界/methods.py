"""Independent check of the grouped rankings and new deletion thresholds."""
from audit import read,save
from fractions import Fraction as Q
from functools import lru_cache
from collections import defaultdict
from itertools import combinations
from math import lcm
import io, contextlib, csv
import check_methods
D={int(r['row']):r for r in read('source/ranks')}
assert all(x['source']==D[int(x['row'])]['source']for x in read('source/external'))
strict=set(range(1,84))-{3,4,5,13,14,15,22,45}-set(range(70,81))
pub={int(r['row83']):r for r in read('source/original')}
def pairs(mode,drop=set()):
 def group(i):
  if i not in pub or mode=='published':return D[i]['method']
  if mode=='omitStudy'or mode.endswith('unique')and int(pub[i]['multiplicity'])>1:return ''
  if pub[i]['compatible']!='either':return pub[i]['compatible']
  return {'eitherCD':'CD','eitherDye':'dye','omitEither':''}[mode.split('_')[0]]
 keep={i for i in (strict-drop)if group(i)}
 G=defaultdict(list)
 for i,j in combinations(sorted(keep),2):
  r,s=D[i],D[j]
  if group(i)!=group(j)or r['source']!=s['source']or not r['source'].startswith('10.')or r['y']==s['y']:continue
  def vote(k):
   u=(int(r[k])-int(s[k]))*(int(r['y'])-int(s['y']))
   return (u>0)-(u<0)
  G[r['source']].append((i,j,vote('keyed')-vote('bayes')))
 return list(map(tuple,G.values())),keep
def stats(g):
 n=sum(map(len,g));v=[sum(x[2]for x in y)for y in g]
 return n,sum(Q(t,len(y))for t,y in zip(v,g))/(2*len(g)),Q(sum(v),2*n)
@lru_cache(None)
def profile(g):
 V=sorted({i for e in g for i in e[:2]})
 code={i:1<<k for k,i in enumerate(V)}
 edges=[(code[i]|code[j],v)for i,j,v in g];best={}
 for mask in range(1<<len(V)):
  n=d=0
  for u,x in edges:
   if not u&mask:n+=1;d+=x
  key=mask.bit_count(),n
  if key not in best or best[key]>d:best[key]=d
 return [(a,b,d)for (a,b),d in best.items()]
def confirm(G,retain,t):
 # Minimum sum of the paper margins conditional on cost and pooled numerator.
 pool=[profile(g)for g in G]
 scale=lcm(*(n for s in pool for i,n,d in s if n))
 opt={(0,0):0}
 for s in pool:
  out={}
  for i,n,d in s:
   if not n and retain:continue
   step=d*scale//n if n else 0
   for (j,v),x in opt.items():
    if i+j>t:continue
    k=i+j,d+v
    if k not in out or out[k]>x+step:out[k]=x+step
  opt=out
 assert t==min(i for (i,v),x in opt.items()if v<0 and x<0)
def check():
 f=io.StringIO()
 with contextlib.redirect_stdout(f):check_methods.main()
 fr=csv.DictReader(io.StringIO(f.getvalue()));out=[]
 for row in fr:
  m=row['mode'];G,K=pairs(m);n,x,y=stats(G)
  assert (len(K),len(G),n,x,y)==tuple(map(Q,[row[k]for k in 'rows papers pairs paper_exact pair_exact'.split()]))
  keep=[]
  for r in read('source/reversals'):
   drop=set(map(int,r['dropped'].split()))
   if max(stats(pairs(m,drop)[0])[1:])<0:keep.append(frozenset(drop&K))
  assert (len(keep),len(set(keep)))==(int(row['still_negative']),int(row['distinct_active_masks']))
  for keep_all,k in enumerate(['','retain_']):
   t=int(row[k+'minimum']);confirm(G,keep_all,t)
   witness=set(map(int,row[k+'witness'].split()))
   R,_=pairs(m,witness)
   assert len(witness)==t and witness<=K and max(stats(R)[1:])<0
   if keep_all:assert len(G)==len(R)
  out.append(list(row.values()))
 assert len(out)==8
 save('methods',' '.join(fr.fieldnames),out)
 print('Two algorithms agree in all 8 scenarios including all 16 deletion thresholds.')
if __name__=='__main__':check()
