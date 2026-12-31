"""Check all reported averages and SDs. Standard library only."""
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
from hashlib import sha256
from math import sqrt
from statistics import median
import csv,json
def rows(file):
 return list(csv.DictReader(open(file,encoding='utf-8-sig',newline='')))
def load():
 q=Path('source/readings.csv')
 assert sha256(q.read_bytes()).hexdigest()=='22612a0f7e617daf667fc1bb4966b5e18761ce36c067a6232b5ba5b2581525a1'
 return [{k:(int(v)if k=='row'else F(v))for k,v in r.items()if v} for r in rows(q)]
def dump(n,o):
 Path(n+'.json').write_bytes((json.dumps(o,indent=1,allow_nan=False,ensure_ascii=False)+'\n').encode())
def write(n,head,ls):
 with open(n+'.csv','w',encoding='utf-8-sig',newline='')as q:
  w=csv.writer(q,lineterminator='\n');w.writerow(head.split());w.writerows(ls)
def avg(v):return sum(v)/len(v)
def var(v):return sum((x-avg(v))**2 for x in v)/(len(v)-1)
def sd(v):return sqrt(var(v))
def overview(x):return dict(n=len(x),mean=float(avg(x)),median=float(median(x)),max=float(max(x)))
def check():
 records=load();assert len(records)==129
 group=Counter();sub=[];out=[];all_sd=[];paired=[];paired_old=[];sets={}
 tol=F(1,10**8)
 for q in records:
  n=q['row']
  a,b=([q[key+j]for key in ['a','b','ratio','p','steep']if key+j in q]for j in ('1','2'))
  v=a+b;u=avg(v);original=q.get('sd')
  g='both' if len(v)==4 else 'ratio' if len(v)==2 and 'ratio1'in q else 'instrument'if 'p1'in q else 'one_run_two_channels'if len(v)==2 else 'one_value'
  group[g]+=1
  assert abs(u-q['avg'])<tol
  val=None;run=None;err=None
  if original is not None:
   assert len(v)>=2
   val=var(v);err=abs(sqrt(val)-float(original))
   assert (original-tol)**2<val<(original+tol)**2
   all_sd.append(float(original))
  else:assert len(v)==1
  if a and b:
   run=var([avg(a),avg(b)]);paired.append(sqrt(run));paired_old.append(float(original))
   if len(a)==len(b)==1:assert run==val
  if g=='both':
   a1,b1=a;a2,b2=b
   d1=b1-a1;d2=b2-a2;m1=avg(a);m2=avg(b)
   R=(m1-m2)**2;C=(d1+d2)**2/4;I=(d1-d2)**2/4
   assert R+C+I==3*val and 2*run==R
   assert 6*val==4*run+d1**2+d2**2
   assert ((a1-b2)**2+(b1-a2)**2-(a1-a2)**2-(b1-b2)**2)/2==d1*d2
   sub.append([n,d1,d2,m1,m2,val,run,R,C,I])
   sets[n]=[val,3*val/4,run,var(a),var(b),var([a1,a2]),var([b1,b2]),var([avg([a1,a2]),avg([b1,b2])])]
  out.append([n,g,len(a),len(b),float(u),float(q['avg']),abs(float(u-q['avg'])),float(original)if original!=None else '',sqrt(val)if val!=None else '',err if err!=None else '',sqrt(run)if run!=None else ''])
 assert group==dict(both=100,ratio=22,instrument=1,one_run_two_channels=4,one_value=2)
 write('reconcile','row mode n1 n2 mean_rebuilt mean_file error_mean sd_file sd_rebuilt error_sd run_sd',out)
 write('decomposition','row d1 d2 m1 m2 four_sd run_sd run_ss channel_ss interaction_ss',[[r[0],*map(float,r[1:5]),*map(sqrt,r[5:7]),*map(float,r[7:])]for r in sub])
 modes={}
 for j,k in enumerate(['four','four_population','averaged_runs','first_run','second_run','first_channel','second_channel','averaged_channels']):
  t=[abs(sqrt(sets[q['row']][j])-float(q['sd']))for q in records if q['row']in sets]
  modes[k]=dict(within1e8=sum(x<1e-8 for x in t),within001=sum(x<=.01 for x in t),max=max(t))
 u=[r[5]for r in sub];v=[r[6]for r in sub];f=list(map(sqrt,u));h=list(map(sqrt,v))
 U=sorted(range(100),key=u.__getitem__,reverse=True);V=sorted(range(100),key=v.__getitem__,reverse=True)
 assert len(set(u))==len(set(v))==100
 cross={str(i):len(set(U[:i])&set(V[:i]))for i in [5,10,20,25,50]}
 threshold={}
 for z in [F(1,4),F(1,2),F(1)]:
  threshold[str(float(z))]=dict(four=sum(i>z*z for i in u),run=sum(i>z*z for i in v),both=sum(i>z*z and j>z*z for i,j in zip(u,v)),possible_run=sum(F(3,2)*i>z*z for i in u))
 tot=[sum(q[k]for q in sub)for k in (7,8,9)]
 assert sum(tot)==3*sum(u)
 C=sorted(sub,key=lambda q:q[8],reverse=True)
 stats=dict(sums=[float(x) for x in tot],pooled=[float(t/sum(tot))for t in tot],
  equal=[float(avg([q[k]/(3*q[5])for q in sub]))for k in (7,8,9)],
  first10=float(sum(q[8]for q in C[:10])/tot[1]),rest=float(sum(q[8]for q in C[10:])/(3*sum(q[5]for q in C[10:]))),
  channel_half=sum(2*q[8]>3*q[5]for q in sub))
 d=dict(counts=dict(group),max_avg=max(q[6]for q in out),max_sd=max(q[9]for q in out if q[9]!=''),
  archive=overview(all_sd),on_both=overview(paired_old),run_both=overview(paired),quad=overview(f),run=overview(h),ss=stats,sd_checks=modes,four_larger=sum(q>t for q,t in zip(u,v)),overlap=cross,threshold=threshold,
  reversed=sum((u[i]-u[j])*(v[i]-v[j])<0 for i in range(100)for j in range(i)))
 assert abs(d['archive']['mean']-0.26200200848031496)<1e-14
 print(json.dumps(d,indent=1));dump('spread',d)
if __name__=='__main__':
 assert __debug__
 check()
