from decimal import Decimal as D,getcontext
from pathlib import Path
from itertools import product
import csv,io,sys,statistics
if not __debug__:raise RuntimeError('Run with assertions')
getcontext().prec=55
def read(n):
 with open(n+'.csv',encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def save(n,h,rows):
 s=io.StringIO();w=csv.writer(s,lineterminator='\n');w.writerow(h.split());w.writerows(rows)
 p=Path(n+'.csv');b=s.getvalue().encode('utf-8-sig')
 if '--generate'in sys.argv:p.write_bytes(b)
 else:assert p.read_bytes()==b,n
def f(q):return f'{q:.9f}'
def seq(z):return ' '.join(map(str,sorted(z)))
R={int(r['row118']):r for r in read('source/external')}
P={int(r['id']):r for r in read('source/panel')}
H=read('source/held')
def selected(t):return {int(q['row118'])for q in P.values()if q[t]=='1'}
U=set(R);K=selected('key16');C=selected('core');T={j for j in U if R[j]['catalog']};A=selected('agree')
assert [len(x)for x in (K,C,T,A)]==[16,45,59,57]and K<=C<=A<=T
models=['NBsTem','TEMPRO','NanoMelt','DeepSTABp']
def matching(g,allow):
 used={}
 def take(k,seen):
  for b in g[k]:
   if b in seen or b not in allow:continue
   seen.add(b)
   if b not in used or take(used[b],seen):
    used[b]=k;return True
  return False
 for t in sorted(g,key=lambda u:len(g[u])):take(t,set())
 return used
def distance(v):
 if not v:return ''
 return f(sum(v)/len(v))
def stats(y,x):
 n=len(y)
 a=sum(x);b=sum(y);u=n*sum(a*b for a,b in zip(x,y))-a*b
 v=n*sum(i*i for i in x)-a*a;w=n*sum(i*i for i in y)-b*b
 ae=sum(abs(a-b)for a,b in zip(x,y));q=sum((a-b)**2 for a,b in zip(x,y))
 return [u/(v*w).sqrt(),ae/n,(q/n).sqrt(),1-n*q/w]
def eval_scores(ids,sw):
 y=[D(sw.get(j,R[j]['actual']))for j in sorted(ids)]
 return [stats(y,[D(R[j][m])for j in sorted(ids)])for m in models]
