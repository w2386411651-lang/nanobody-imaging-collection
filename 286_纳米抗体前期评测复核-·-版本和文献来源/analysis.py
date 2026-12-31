"""Archival statistics, Python standard library. No prediction or model fitting."""
from pathlib import Path
from math import sqrt,fsum
from itertools import combinations
import csv,json,io,contextlib
import check_weights as independent
def read(n):return list(csv.DictReader(Path(n+'.csv').open(encoding='utf-8-sig')))
def fmt(v):return f'{v:.12f}'if type(v)==float else v
def save(s,h,rows):
 with Path(s+'.csv').open('w',encoding='utf8',newline='')as f:
  z=csv.writer(f,lineterminator='\n');z.writerow(h.split())
  for row in rows:z.writerow(list(map(fmt,row)))
M=('NBsTem','TEMPRO','NanoMelt','DeepSTABp')
metrics=('Pearson','MAE','RMSE','within_Pearson')
def numeric(d):return dict(group=d.get('group','old'),**{k:float(d[k])for k in ('actual',*M) if k in d})
R={int(t['row118']):numeric(t)for t in read('source/scores')}
G={g:[i for i in R if R[i]['group']==g]for g in 'ABCETU'}
A,B,C,E,T,U=G.values()
G['U59']=sorted(A+B+C+E+U)
G['U50']=sorted(A+B+E+U)
G['All']=list(R)
G['All109']=[j for j in R if j not in C]
G['U58']=[j for j in G['U59']if j!=114]
G['U49']=[j for j in G['U50']if j!=114]
G['U37']=sorted(C+E+U)
G['U28']=sorted(E+U)
G['U46']=[j for j in G['U59'] if j not in A]
G['U50noB']=[j for j in G['U59'] if j not in B]
G['U57']=[j for j in G['U59'] if j not in E]
for m in ('AB','AC','BC','ABC','ABE','ABCE'):G[m]=sorted([i for g in m for i in G[g]])
old=read('source/editions')
past={int(t['row131']):numeric(t)for t in old}
def moment(rows,m):
 n=len(rows)
 avg=lambda it:fsum(it)/n
 x=[v[m]for v in rows];y=[v['actual']for v in rows]
 u=avg(x);v=avg(y)
 return (u,v,avg((a-u)**2 for a in x),avg((b-v)**2 for b in y),avg((a-u)*(b-v)for a,b in zip(x,y)),avg(abs(a-b)for a,b in zip(x,y)),avg((a-b)**2 for a,b in zip(x,y)))
def blend(pairs):
 h=[(w,h)for w,h in pairs if w>0]
 assert abs(fsum(w for w,z in h)-1)<1e-10
 x,y,vx,vy,c,mae,mse=[fsum(w*z[i]for w,z in h)for i in range(7)]
 dx=fsum(w*(t[0]-x)**2 for w,t in h);dy=fsum(w*(t[1]-y)**2 for w,t in h)
 cov=fsum(w*(t[0]-x)*(t[1]-y)for w,t in h)
 return ((c+cov)/sqrt((vx+dx)*(vy+dy)),mae,sqrt(mse),c/sqrt(vx*vy)if vx*vy>0 else '')
def sets(ids,m,data=R,equal=False):
 groups={}
 for j in ids:groups.setdefault(data[j]['group'],[]).append(data[j])
 return blend([(1/len(groups)if equal else len(rows)/len(ids),moment(rows,m))for rows in groups.values()])
def scores():
 for g,ids in G.items():
  for m in M:yield g,len(ids),m,*sets(ids,m)
 for g in ('AB','ABC','ABCE','ABE','BC'):
  for m in M:yield 'equal_'+g,len(G[g]),m,*sets(G[g],m,equal=True)
 for g,z in [('v131',list(past)),('v13',[int(t['row131'])for t in old if not t['row118']])]:
  for m in (M[0],M[1],M[3]):yield g,len(z),m,*sets(z,m,past)
def gap(z,k=0):return sets(z,M[0])[k]-sets(z,M[1])[k]
def stress():
 for g in ('A','B','AB','ABC','ABCE','U59','U50','U58','U49','All','All109'):
  for k in range(3):
   z=G[g];q=[gap([i for i in z if i!=j],k)for j in z]
   yield 'leave_one',g,1,metrics[k],gap(z,k),len(q),min(q),max(q),sum(x>0 for x in q),sum(x<0 for x in q)
 for n in range(10):
  q=[gap([j for j in G['U59']if j not in drop])for drop in combinations(C,n)]
  yield 'remove_C','U59',n,metrics[0],gap(G['U59']),len(q),min(q),max(q),sum(x>0 for x in q),sum(x<0 for x in q)
def vec(rows,m):
 h=[R[i][m]for i in rows];u=fsum(h)/len(h);v=sqrt(fsum((z-u)**2 for z in h))
 return [(t-u)/v for t in h]
units={int(t['row118']):float(t['half_unit'])for t in read('source/pairs')}
def bounds():
 for g in ('A','B','C','AB','ABC','ABCE','U59','U50','All','All109'):
  rows=G[g];n=len(rows)
  for k in range(3):
   ranked=sorted(M,key=lambda m:sets(rows,m)[k],reverse=k==0)
   for m,l in dict.fromkeys([(ranked[0],ranked[1]),M[:2]]):
    weights=[u-v for u,v in zip(vec(rows,m),vec(rows,l))]
    lo=[];mid=[];hi=[]
    for j,i in enumerate(rows):
     a,b,t=R[i][m],R[i][l],R[i]['actual'];d=units.get(i,0.)
     def f(y):
      if k==0:return weights[j]*(y-60)
      if k==1:return (abs(y-a)-abs(y-b))/n
      return ((y-a)**2-(y-b)**2)/n
     q=[f(y)for y in (t-d,t+d,a,b)if t-d<=y<=t+d]
     lo.append(min(q));mid.append(f(t));hi.append(max(q))
    yield g,m,l,('Pearson_numerator','MAE','MSE')[k],fsum(lo),fsum(mid),fsum(hi),int(fsum(lo)*fsum(hi)>0)

mom={(a,m):moment([R[j]for j in G[a]],m)for a in 'ABCE'for m in M}
def mix(w,q,m):
 return blend([(w,mom['A',m]),((1-w)*q,mom['B',m]),((1-w)*(1-q),mom['C',m])])
def roots():
 for q in (1,.75,.5,.25,0):
  for k in (0,1,2,3):
   diff=lambda a:mix(a,q,M[0])[k]-mix(a,q,M[1])[k]
   lo,hi=0.,1.
   assert diff(lo)*diff(hi)<0
   for _ in range(55):
    z=(lo+hi)/2
    if diff(z)*diff(0)>0:lo=z
    else:hi=z
   w=(lo+hi)/2
   yield q,metrics[k],w,mix(w,q,M[0])[k],diff(0),diff(1)
def run():
 save('scores','set n model Pearson MAE RMSE within_Pearson',scores())
 save('moments','article model mean_pred mean_ref var_pred var_ref cov MAE MSE',((a,m,*t)for (a,m),t in mom.items()))
 save('thresholds','B_share_of_BC metric A_tie common_score delta_at_no_A delta_at_all_A',roots())
 save('robust','method set removed metric original cases low high positive negative',stress())
 save('rounding','set first second contrast low original high stable_direction',bounds())
 print('Done. Article-weight calculations, earlier version and deletion analyses written.')
if __name__=='__main__':run()
