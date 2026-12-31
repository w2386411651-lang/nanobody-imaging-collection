"""Rebuild all counts from the locked schedules, including held-back tie status."""
from certificate import schedule
from common import *
from fractions import Fraction
import sys,io
def table(n,h,data):
 s=io.StringIO()
 out=csv.writer(s,lineterminator='\n');out.writerow(h.split());out.writerows(data)
 b=s.getvalue().encode('utf-8-sig')
 f=Path(n+'.csv')
 if '--generate'in sys.argv:f.write_bytes(b)
 else:assert f.read_bytes()==b,n
T={tuple(map(int,row.values()))for row in read('source/equal')}
N=['one','two','fixed','complete','two_posthoc']
W={k:schedule(k,t)for k,t in zip(N,[1,2,3,3,2])}
def hits(k,i,j):return ''.join(str(t+1)for t,(a,b)in enumerate(zip(W[k][i],W[k][j]))if a==b)
def h(i,j):return [hits(k,i,j)or '-'for k in N]
table('pairs','group i j equal blocked '+' '.join(N),[[owner[i],i,j,int((i,j)in T),int((i,j)in locked),*h(i,j)]for i,j in miss])
by=[]
for g,v in groups.items():
 P=set(combinations(v,2));d=P&set(miss);R=d-T
 by.append([g,len(v),len(P),len(P-T),len(d),len(R),len(d&set(locked)),*[sum(any(int(l)<=t for l in hits('complete',i,j))for i,j in R)for t in (1,2,3)]])
table('groups','group n all different missing missing_diff blocked diff1 diff2 diff3',by)
u=[];tot=[]
B={(r['plan'],int(r['after'])):r for r in read('random_summary')}
for name,w in W.items():
 q={e:Fraction(1)for e in miss}
 for t in range(len(w[1])):
  C={}
  for k,v in idx.items():
   y=C[k]=tuple(sum(w[i][t]==a for i in v)for a in D)
   if y!=caps[k]:u.append([name,t+1,k,*caps[k],*y,sum(abs(a-b)for a,b in zip(caps[k],y))//2])
  for i,j in miss:
   g,l=G[i],G[j]
   num=sum(a*b for a,b in zip(C[g],C[l]))-(len(idx[g])if g==l else 0)
   den=len(idx[g])*(len(idx[l])-int(g==l))
   q[i,j]*=1-Fraction(num,den)
  remain={(i,j)for i,j in miss if not share(w[i][:t+1],w[j][:t+1])}
  n=853-len(remain);d=821-len(remain-T);ex=sum(1-v for v in q.values());ed=sum(1-v for e,v in q.items()if e not in T)
  if name!='two_posthoc':
   r=B[name,t+1]
   assert abs(float(r['expectation'])-float(ex))<0.000001 and int(r['witness'])==n
   dist=sorted(int(x['r'+str(t+1)])for x in read('random_'+name))
   assert len(dist)==10000 and [dist[i]for i in [0,249,4999,9749,9999]]==[int(r[j])for j in ('min','q025','median','q975','max')]
   assert sum(dist)/10000==float(r['mean'])
  tot.append([name,t+1,n,d,n-d,len(remain),len(remain-T),len({owner[i]for i,j in remain}),round(float(ex),5),round(float(ed),5)])
table('changes','plan round stratum old0 old1 old2 new0 new1 new2 cost',u)
table('totals','plan after repaired different tied remaining remaining_diff groups_left expected expected_diff',tot)
print(*tot,sep='\n')
