"""Read-only source-exclusion audit. Rebuild CSV summaries with --generate."""
from linked import *
from certificate import schedule
import sys,io,statistics
def table(n,h,data):
 s=io.StringIO()
 out=csv.writer(s,lineterminator='\n');out.writerow(h.split());out.writerows(data)
 b=s.getvalue().encode('utf-8-sig');f=Path(n+'.csv')
 if '--generate'in sys.argv:f.write_bytes(b)
 else:assert f.read_bytes()==b,n
def joined(v):return ''.join(map(str,v))or '-'
T={tuple(map(int,r.values()))for r in read('source/equal')}
diff=set(pairs)-T
assert len(diff)==2479 and len(required)==42 and len(papers)==58
A=sorted(diff-set(miss))
assert len(A)==1658
def left(i,j,V,t):
 return sum(orig[h][t]!=orig[i][t] for h in V)
B=[]
for i,j in A:
 k=pid[i];assert k==pid[j]
 t=[r for r in D if orig[i][r]==orig[j][r]]
 U=[left(i,j,papers[k],r)for r in t];V=[left(i,j,wide[k],r)for r in t]
 # Pair-specific lower bound even after reallocating the other rows within exact quotas.
 def best(v):
  h=Counter(G[r]for r in v)
  return min(sum(max(0,m-caps[g][a])for g,m in h.items())for a in D if all(caps[g][a]>=m for g,m in Counter([G[i],G[j]]).items()))
 b,c=best(papers[k]),best(wide[k])
 assert b<=min(U) and c<=min(V)
 B.append([k,owner[i],i,j,joined(r+1 for r in t),min(U),min(V),b,c])
table('exposure','paper group i j old_rounds train403 train405 floor403 floor405',B)
for c in range(5,9):
 vals=[b[c]for b in B]
 print(c,'median',statistics.median(vals),'max',max(vals),'>=1,5,10,20',[sum(v>=q for v in vals) for q in [1,5,10,20]])
assert sum(b[5]==0 for b in B)==sum(b[6]==0 for b in B)==9
paperset=['old','fixed','complete','two','one','paper0','paper1','paper2','paper_all','paper_linked']
rounds=[0,3,3,2,1,1,1,2,1,1]
cost=[0,0,6,16,73,0,74,70,75,77]
def audit(name,R,price):
 w=orig if name=='old'else schedule(name,R)
 C=0
 for t in range(R):
  for g,v in idx.items():
   x=Counter(w[i][t]for i in v)
   C+=sum(max(0,x[a]-caps[g][a])for a in D)
 assert C==price
 def cover(z,now):
  return {k for k,v in z.items()if anyfull(v,w)or (not now and anyfull(v,orig))}
 x=cover(papers,False);y=cover(wide,False)
 u=cover(papers,True);v=cover(wide,True)
 if name=='paper0':assert x=={k for k in papers if not min(lb[k])}
 if name in ('paper1','paper2'):assert len(x)==58
 if name=='paper_all':assert len(u)==58
 if name=='paper_linked':
  assert len(v)==58 and all(anyfull(s,w)for s in linked)
 def count(z,Q=diff):return sum(pid[i] in z for i,j in Q)
 a=[name,R,C,sum(share(orig[i],orig[j])or share(w[i],w[j])for i,j in diff),len(x),count(x,pairs),count(x),len(y),count(y),len(u),len(v),count(v)]
 print(a)
 return a,w
res=[audit(*x)for x in zip(paperset,rounds,cost)]
table('doi_summary','plan new_rounds cost samefold_diff doi403 whole_all403 whole_diff403 doi405 whole_diff405 alone403 alone405 alone_diff405',[a for a,w in res])
V=[]
for k,v in papers.items():
 q=[e for e in pairs if pid[e[0]]==k]
 assert all(pid[j]==k for i,j in q)
 V.append([k,title[k],len(v),len(wide[k]),min(v),len(q),len(set(q)-T),min(lb[k]),*[joined(anyfull(v,w))for a,w in res]])
table('doi_detail','paper doi n403 n405 first_row pairs diff min_cost '+' '.join(paperset),V)
assert sum(min(lb[k])for k in required)==70 and len([k for k in required if min(lb[k])])==15
if '--generate'not in sys.argv:
 import doi_lower
 assert exact(papers.values())==75 and exact(parts0)==77
 print('Verified source bounds and schedules.')
