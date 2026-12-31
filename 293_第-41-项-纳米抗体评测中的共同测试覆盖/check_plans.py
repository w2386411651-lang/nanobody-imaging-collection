"""Direct independent checks. Operates on anonymous assignments and source indices only."""
import csv,hashlib
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
from fractions import Fraction as Q
from math import comb
if not __debug__:raise RuntimeError("Enable assertions")
def rows(name):
 with open(name+'.csv',encoding='utf-8-sig',newline='')as stream:return list(csv.DictReader(stream))
def decode(f,keys):
 z=rows(f);assert [int(x['row'])for x in z]==list(range(1,641))
 return [tuple(int(x[t])for t in keys)for x in z]
def meets(w,a,b):return sum(x==y for x,y in zip(w[a],w[b]))
def main():
 assert hashlib.sha256(Path('source/papers.csv').read_bytes()).hexdigest()=='bbcf5668bda77969bdd69809998a595eb3a15c93eac5c07edfb146f10f03172b'
 g=[int(r['stratum'])for r in rows('source/strata')]
 idx=[[i for i,x in enumerate(g)if x==j]for j in range(38)]
 d=defaultdict(list)
 for r in rows('source/papers'):d[r['doi'],r['method']].append(int(r['row'])-1)
 A=[(k,a)for k,a in d.items()if len(a)>1];assert len(A)==47
 a=decode('source/strata','abc');b=decode('folds',['new1','new2','new3'])
 c=decode('protected','abc');t=decode('relaxed','abc')
 assert [i for i in range(640)if c[i]!=t[i]]==[214,572]
 assert c[214]==t[572] and c[572]==t[214]
 z=b.copy()
 for r in rows('swaps'):
  i,j=int(r['row1'])-1,int(r['row2'])-1
  assert g[i]==g[j]
  z[i],z[j]=z[j],z[i]
 assert z==c
 assert set(A[42][1])>=set(idx[32])and len(A[42][1])==4 and len(idx[32])==3
 assert set(A[44][1])==set(idx[34]+idx[35])and len(idx[34])==2 and len(idx[35])==1
 for u in range(3):assert {a[i][u]for i in idx[34]}=={1,2}and a[idx[35][0]][u]==0
 for w,scheme in zip([a,b,c,t],rows('schemes'),strict=True):
  for row in w:assert set(row)<={0,1,2}
  for v in zip(*w):assert list(map(v.count,range(3)))==[214,213,213]
  hist=Counter(meets(w,i,j)for i,j in combinations(range(640),2))
  assert [hist[k]for k in range(4)]==[int(scheme[k])for k in ('zero','one','two','three')]
  fee=0
  for v in idx:
   for u in range(3):
    new=Counter(w[i][u]for i in v);old=Counter(a[i][u]for i in v)
    assert max(new[h]for h in range(3))-min(new[h]for h in range(3))<=1
    fee+=sum((new-old).values())
   if w is not a:
    flags=[meets(w,i,j)>0 for i,j in combinations(v,2)]
    assert sum(flags)==sum(meets(b,i,j)>0 for i,j in combinations(v,2))
  assert fee==int(scheme['cost'])==(4 if w is t else 0)
  acc=[];trip=0;improve=0
  for j,((k,r),x)in enumerate(zip(A,rows('paper_summary'),strict=True)):
   assert (x['doi'],x['method'])==k
   hist=Counter(meets(w,i,l)for i,l in combinations(r,2));n=comb(len(r),2);m=n-hist[0]
   assert n==int(x['pairs'])and m==int(x[scheme['design']])
   acc.append(Q(m,n));trip+=hist[3]
   if w is c or w is t:assert m>=int(x['original'])
   improve+=m>int(x['original'])
  assert trip==int(scheme['group_triple']) and improve==int(scheme['improved'])
  assert abs(float(sum(acc)/47)-float(scheme['group_mean']))<1e-14
  if w is c:assert acc[44]==0 and min(acc[:44]+acc[45:])==Q(1,2)
  if w is t:assert min(acc)==Q(1,2) and acc[44]==Q(2,3)
  print(scheme['design'],'cost',fee,'mean',float(sum(acc)/47),'improved',improve)
if __name__=='__main__':main()
