"""Exact scaled integers and independent controls for the principal contrasts."""
from independent import *
from functools import lru_cache
from statistics import mean
import sys
def read(n):
 with open(n+'.csv',encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def eq(a,b):assert abs(float(a)-float(b))<5.1e-9,(a,b)
def compare():
 data=list(recount())
 assert len(data)==2736
 tab={(int(n),k,m,s,w,a):(b,d,l,h,Fraction(y))for n,k,m,s,w,a,b,d,l,h,x,y in data}
 for r in read('summary'):
  if r['version']!='raw':continue
  for w in ['paper','unit']:
   k=r['type'];mul=100 if k=='pair'else 1
   a=(403 if r['method']=='unique403' else 405,k,'all' if r['method']=='all_contrasts' else 'extreme','combined' if r['subset']=='all'else r['subset'],w,'mean56')
   b,d,l,h,x=tab[a];assert b==int(r['items'])and d==int(r['papers'])
   eq(r['paper_mean'if w=='paper'else'item_mean'],mul*x)
   if w=='paper':eq(r['low'],mul*float(l));eq(r['high'],mul*float(h))
 for r in read('settings'):
  if r['version']=='raw':
   for w in ['paper','unit']:
    z=tab[405,r['type'],'extreme','combined',w,r['setting']][-1]
    eq(r['paper_mean' if w=='paper'else 'item_mean'],z*(100 if r['type']=='pair'else 1))
 print("Independent exact summaries and settings agree")
def check_controls():
 F,Y,P,blocks,names=load()
 base={int(r['row'])-1:r['doi']for r in records('papers')}
 members=defaultdict(set)
 for r in records('papers')+records('multiple'):members[r['doi']].add(int(r['row'])-1)
 def band(i,j):return sum(abs(Y[i]-Y[j])>=q*SCALE for q in [2,5,10])
 @lru_cache(None)
 def metric(t,i,j):
  if j==-1:return Fraction(sum(abs(p[t][i]-Y[i])for p in P),SCALE*56)
  v=sum(1 if p[t][i]==p[t][j]else 2*int((p[t][i]>p[t][j])==(Y[i]>Y[j]))for p in P)
  return Fraction(50*v,56)
 @lru_cache(None)
 def ctrl(d,a,b,f,h,B):
  rows=sorted(i for i in base if F[a][i]==f and F[b][i]==h and base[i]!=d)
  if B<0:q=[metric(a,i,-1)-metric(b,i,-1)for i in rows]
  else:q=[metric(b,i,j)-metric(a,i,j)for i,j in combinations(rows,2)if Y[i]!=Y[j]and base[i]!=base[j]and band(i,j)==B]
  return len(q),mean(q)
 def count(i,t):return sum(F[t][k]!=F[t][i]for k in members[base[i]])
 bykey=defaultdict(list)
 for row in read('items'):
  i,j=int(row['i'])-1,int(row['j']or 0)-1;dx=base[i]
  T=[t for t in range(3)if j<0 or F[t][i]==F[t][j]]
  l=min(count(i,t)for t in T);h=max(count(i,t)for t in T)
  assert l==int(row['low_n'])<int(row['high_n'])==h
  steps=[(a,b)for a in T for b in T if count(i,a)==l and count(i,b)==h]
  values=[(metric(b,i,j)-metric(a,i,j))*(1 if j>=0 else -1)for a,b in steps]
  drift=[ctrl(dx,a,b,F[a][i],F[b][i],band(i,j)if j>=0 else -1)for a,b in steps]
  assert len(steps)==int(row['contrasts'])and min(w for w,c in drift)==int(row['min_controls'])
  raw=mean(values);adj=raw-mean(c for w,c in drift)
  eq(row['delta'],raw);eq(row['adjusted'],adj)
  bykey[row['type'],dx].append(adj)
 for r in read('papers'):eq(r['adjusted'],mean(bykey[r['type'],r['doi']]))
 print("All 701 item-level changes and controls and 70 paper summaries agree")
if __name__=='__main__':compare();check_controls()
