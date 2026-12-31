"""Exhaust the 720 one-to-one maps using decimal arithmetic."""
from decimal import Decimal as D,getcontext
import csv,json,itertools,statistics as st
from pathlib import Path
getcontext().prec=55
def read(p):return json.loads(Path(p).read_bytes(),parse_float=D)
raw=read('source/raw.json')
obs=read('source/observations.json')
P=list(itertools.permutations(range(6)));id0=P[0];swap=(4,1,2,3,0,5)
def save(f,rows):
 with open(f+'.csv','w',encoding='utf-8-sig',newline='')as h:
  w=csv.DictWriter(h,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader()
  for r in rows:w.writerow({k:(str(round(v,12)) if isinstance(v,D) else v)for k,v in r.items()})
def label(p):return ''.join(str(i+1)for i in p)
def mean(x):return sum(x)/D(len(x))
def metrics(x,y,p):
 y=[y[i]for i in p];d=[a-b for a,b in zip(x,y)];u=[a-mean(x)for a in x];v=[a-mean(y)for a in y]
 z=[abs(a)for a in d]
 return dict(mae=mean(z),worst=max(z),bias=mean(d),rmse=mean([a*a for a in d]).sqrt(),r=sum(a*b for a,b in zip(u,v))/(sum(a*a for a in u)*sum(b*b for b in v)).sqrt(),pos=sum(a>0 for a in d),adj_mae=mean([abs(a-st.median(d))for a in d]),adj_worst=(max(d)-min(d))/2)
def temps():
 rows=[];first=[]
 for k in ['S2','NM','NB']:
  y=[s[k]for s in raw]
  for q in ['paper','local','all','reported']:
   x=[s['reported']for s in raw]if q=='paper'else [r['t']for r in obs if r['w']==q]
   m=[metrics(x,y,p)for p in P]
   for i in [0,P.index(swap)]:first.append(dict(table=k,window=q,perm=label(P[i]),**m[i]))
   d=dict(table=k,window=q)
   for c in ['mae','worst']:
    v=[r[c]for r in m];j=1+v[1:].index(min(v[1:]))
    d.update({c:v[0],c+'_alt':v[j],c+'_alt_id':label(P[j]),c+'_better':sum(a<v[0]for a in v),c+'_same':sum(a==v[0]for a in v),c+'_min':min(v),c+'_nmin':v.count(min(v))})
   for z in [1,2,3,5]:d['count_'+str(z)]=sum(r['worst']<=z for r in m)
   rows.append(d)
 save('temp_all',rows);save('temp_swap',first)
def bounds(m,p,op):
 return [op([m[i][j][b]for i,j in enumerate(p)])for b in [0,1]]
def compare(m,p,op):
 ix=[i for i,j in enumerate(p) if i!=j]
 if not ix:return 'eq',D(0),D(0)
 if op==mean:
  l=sum(m[i][p[i]][0]-m[i][i][1]for i in ix)/6
  u=sum(m[i][p[i]][1]-m[i][i][0]for i in ix)/6
  return ('lt' if u<0 else 'gt' if l>0 else 'na'),l,u
 a,b=bounds(m,id0,max);c,d=bounds(m,p,max)
 if d<a:return 'lt',c-b,d-a
 if c>b:return 'gt',c-b,d-a
 shared=max([m[i][i][0]for i in range(6)if i not in ix],default=-1)
 if shared>=max(max(m[i][p[i]][1],m[i][i][1])for i in ix):return 'eq',D(0),D(0)
 return 'na',c-b,d-a
def main():
 temps()
 cells={(r['window'],int(r['id']),D(r['target'])):(D(r['lower'])*100,D(r['upper'])*100)for r in csv.DictReader(open('checked.csv',encoding='utf-8-sig'))}
 assert len(cells)==306
 allrows=[];short=[];charts=[];pairs=[]
 for w in ['local','all','reported']:
  x=[s for s in obs if s['w']==w]
  for k in ['S2','NM','NB']:
   y=[r[k]for r in raw]
   m=[[cells[w,i+1,t]for t in y]for i in range(6)]
   inside=[[s['X'][0]<=t<=s['X'][-1]for t in y]for s in x]
   ok=[all(inside[i][j]for i,j in enumerate(p))for p in P]
   for i,r in enumerate(x):
    pairs.append(dict(table=k,window=w,id=i+1,left=r['X'][0],right=r['X'][-1],edge=r['edge'],in_window=int(inside[i][i]),target=y[i],joint=r['t'],ratio=raw[i]['reported'],lo=m[i][i][0],hi=m[i][i][1]))
   for op in [max,mean]:
    name=op.__name__
    al=[bounds(m,p,op)for p in P];cmp=[compare(m,p,op) for p in P]
    for j,p in enumerate(P):
     allrows.append(dict(table=k,window=w,score=name,perm=label(p),inside=int(ok[j]),lo=al[j][0],hi=al[j][1],status=cmp[j][0],delta_lo=cmp[j][1],delta_hi=cmp[j][2]))
    ss=P.index(swap)
    for windowed in [False,True]:
     ids=[i for i in range(720)if ok[i]or not windowed]
     alt=[j for j in ids if j]
     best=min(alt,key=lambda j:al[j][1])
     z=dict(table=k,window=w,score=name,only_inside=int(windowed),n=len(ids),original_in=int(ok[0]),swap_in=int(ok[ss]),base_lo=al[0][0],base_hi=al[0][1],alt_min_lo=min(al[j][0]for j in alt),alt_min_hi=al[best][1],example=label(P[best]),swap_delta_lo=cmp[ss][1],swap_delta_hi=cmp[ss][2])
     for c in ['lt','eq','gt','na']:z[c]=sum(cmp[j][0]==c for j in alt)
     z['one_def']=sum(al[j][1]<=1 for j in ids) if op==max else ''
     z['one_pos']=sum(al[j][0]<=1 for j in ids) if op==max else ''
     short.append(z)
     if not windowed:print(k,w,name,*[round(z[c],5)for c in ['base_lo','base_hi','alt_min_lo','alt_min_hi','swap_delta_lo','swap_delta_hi']],z['lt'],z['eq'],z['na'],z['one_pos'])
   charts.append(dict(w=w,k=k,cost=m,inside=inside))
 save('signals',short);save('permutations',allrows);save('rows',pairs)
 Path('charts.json').write_text(json.dumps(charts,default=float,separators=(',',':')),encoding='utf8')
if __name__=='__main__':main()
