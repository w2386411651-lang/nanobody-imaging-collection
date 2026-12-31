"""Bounds and version controls, no fitted or imputed predictions."""
from pathlib import Path
from collections import Counter,defaultdict
import csv,hashlib,math,json,re
from decimal import Decimal as D
from fractions import Fraction as F
from math import sqrt,comb
from statistics import median
import itertools,bisect
def read(s):
 with Path(s+'.csv').open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def fmt(v):return f'{v:.12f}' if type(v)==float else v
def out(name,h,rows):
 with Path(name+'.csv').open('w',encoding='utf-8',newline='')as f:
  wr=csv.writer(f,lineterminator='\n');wr.writerow(h.split())
  for r in rows:wr.writerow([fmt(v)for v in r])
def d(v):
 k=D(v)*100;assert k==int(k);return int(k)
models=['NBsTem','TEMPRO','DeepSTABp']
raw=read('source/combined')
states={int(t['row131']):t['membership']for t in read('source/patch')}
def convert(t):
 j=int(t['row131'])
 return dict(i=j,c=int(t['catalog_flag']),g=t['article'],state=states[j],**{k:d(t[k])if t[k]else None for k in ['actual',*models,'NanoMelt']})
R=list(map(convert,raw))
visible=[r for r in R if r['NanoMelt']is not None]
missing=[r for r in R if r['NanoMelt']is None]
assert len(visible)==118 and len(missing)==13
assert all((r['state']=='minus')==(r['NanoMelt']is None)for r in R)
def stats(rows,m):
 a=[r[m]for r in rows];y=[r['actual']for r in rows]
 return (len(a),sum(y),sum(v*v for v in y),sum(a),sum(v*v for v in a),sum(v*t for v,t in zip(a,y)),sum(abs(v-t)for v,t in zip(a,y)),sum((v-t)**2 for v,t in zip(a,y)))
def add(x,y):return tuple(v+t for v,t in zip(x,y))
def basic(t):
 n,sy,yy,sx,xx,xy,ae,se=t
 return yy*n-sy**2,xx*n-sx**2,xy*n-sy*sx
def score(t):
 a,b,c=basic(t)
 return c/sqrt(a*b),t[-2]/(100*t[0]),sqrt(t[-1]/t[0])/100
def frontier(known,ref):
 # Fixed part must have strictly positive covariance.
 y,x,c=basic(known);v=basic(ref)[0]
 assert c>0 and x>0 and y>0 and v>0
 den=known[0]*x*v
 num=den-ref[0]*(y*x-c*c)
 assert 0<num<=den
 return num,den
def upper(known,ref):
 num,den=frontier(known,ref)
 return sqrt(num/den),known[-2]/(ref[0]*100),sqrt(known[-1]/ref[0])/100
def win(known,ref):
 a,b,c=basic(ref);p,q=frontier(known,ref)
 return (int(c<0 or p*a*b>q*c*c),int(known[-2]<ref[-2]),int(known[-1]<ref[-1]))
def groups():
 yield 'full',R
 yield 'all118',visible
 yield 'no_catalog',[r for r in R if not r['c']]
 yield 'nonzero',[r for r in R if r['actual']!=r['NBsTem']]
 yield 'both',[r for r in R if not r['c'] and r['actual']!=r['NBsTem']]
 yield 'verified33',[r for r in R if r['g']]
 yield 'recent24',[r for r in R if r['g'] in ('A','B','E')]
 yield 'without16',[r for r in R if r['state']!='both']
 yield 'only102',[r for r in R if r['state']=='context']
 yield 'free29',[dict(r,NanoMelt=None)if r['state']=='both'else r for r in R]
def bounds():
 for group,rows in groups():
  fixed=[r for r in rows if r['NanoMelt']is not None]
  known=stats(fixed,'NanoMelt');ref=stats(rows,'NBsTem')
  # At zero missing errors, their only effect is to add label moments.
  others=[r['actual']for r in rows if r['NanoMelt']is None]
  s=sum(others);u=sum(x*x for x in others);k=len(others)
  perfect=add(known,(k,s,u,s,u,u,0,0))
  for model in models:
   z=stats(rows,model)
   delta=z[-1]-known[-1];delta1=z[-2]-known[-2]
   yield group,len(rows),k,model,*score(z),*upper(known,ref),score(perfect)[0],*win(known,z),delta1/100,delta/10000,(sqrt(delta/k)/100 if k and delta>=0 else '')
def enumerate_sets():
 known=stats(visible,'NanoMelt');ref=stats(visible,'NBsTem')
 for k in range(14):
  row=[]
  for z in itertools.combinations(missing,k):
   t=add(ref,stats(z,'NBsTem'))
   s=sum(v['actual']for v in z);u=sum(v['actual']**2 for v in z)
   d=add(known,(k,s,u,s,u,u,0,0))
   a,b,c=basic(t);y,x,w=basic(d)
   wins=win(known,t)
   both=w>0 and (c<0 or w*w*a*b>c*c*x*y) and wins[2]
   row.append([*wins,int(both),upper(known,t)[0]-score(t)[0],t[-2]-known[-2],t[-1]-known[-1]])
  assert len(row)==comb(13,k)
  vals=list(zip(*row))
  yield k,len(row),*[sum(z)for z in vals[:4]],min(vals[4]),max(vals[4]),max(vals[5])/100,max(vals[6])/10000

def versions():
 data=read('source/version83')
 for g,rs in [('all',data),('linked',[t for t in data if t['row118']]),('other',[t for t in data if not t['row118']])]:
  base=[{k:d(t[k])for k in ['actual','NBsTem_Feb','NBsTem_final','NanoMelt']}for t in rs]
  a,b=[Counter(r[m]for r in base)for m in ('NBsTem_Feb','NBsTem_final')]
  ds=[abs(t['NBsTem_final']-t['NBsTem_Feb'])for t in base]
  wins=sum(abs(t['NBsTem_final']-t['actual'])<abs(t['NBsTem_Feb']-t['actual'])for t in base)
  ties=sum(abs(t['NBsTem_final']-t['actual'])==abs(t['NBsTem_Feb']-t['actual'])for t in base)
  for m in ('NBsTem_Feb','NBsTem_final','NanoMelt'):
   yield g,len(base),m,*score(stats(base,m)),wins,ties,sum(ds)/len(ds)/100,min(ds)/100,median(ds)/100,max(ds)/100,sum((a&b).values())
def links():
 s={t['row118']:t for t in raw if t['row118']}
 data=[t for t in read('source/version83') if t['row118']]
 for m in ('actual','NBsTem_Feb','NBsTem_final','NanoMelt'):
  for n in ('actual','NBsTem','NanoMelt'):
   d0=[abs(d(t[m])-d(s[t['row118']][n]))for t in data]
   yield m,n,len(data),d0.count(0),median(d0)/100,max(d0)/100
def timeline():
 w=defaultdict(list)
 for t in read('source/orders'):w[t['version']].append(int(t['label_id']))
 for k,v in w.items():
  c=Counter(v)
  yield k,len(v),len(c),len(set(v)&set(w['feb19'])),len(set(v)&set(w['apr24'])),sum(r['i']in c for r in missing)
def overlaps():
 sets=defaultdict(list)
 for t in read('source/namecheck'):sets[t['panel']].append(t)
 for k,rows in sets.items():
  for state in ('all','minus','retained'):
   z=[t for t in rows if state=='all'or(states[int(t['row131'])]=='minus')==(state=='minus')]
   yield k,state,len(z),sum(int(t['candidates'])>0 for t in z),sum(t['candidates']=='1'for t in z),sum(int(t['same_number'])>0 for t in z)
def run():
 out('bounds','group total missing comparator r_fixed MAE_fixed RMSE_fixed r_max MAE_min RMSE_min r_if_zero can_win_r can_win_MAE can_win_RMSE AE_margin SSE_margin missing_RMSE_tie',bounds())
 out('subsets','returned subsets can_win_r can_win_MAE can_win_RMSE win_both_at_zero min_best_r_gap max_best_r_gap max_AE_margin max_SSE_margin',enumerate_sets())
 out('versions','set n column Pearson MAE RMSE improved tied mean_change min_change median_change max_change equal_reordered',versions())
 out('links','field83 field118 n equal median_abs_gap max_abs_gap',links())
 out('timeline','version n unique_labels same_as_feb131 same_as_apr118 of_missing13',timeline())
 out('overlaps','panel status n matching_name unique_name same_Tm',overlaps())
 print('Calculated full and sensitivity bounds, 8192 subsets and chronology.')
if __name__=='__main__':run()
