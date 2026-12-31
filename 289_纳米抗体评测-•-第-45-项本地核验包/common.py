from collections import defaultdict,Counter
from pathlib import Path
import csv,io,sys
from fractions import Fraction as Fr
from itertools import combinations,product
from math import comb
if not __debug__:raise RuntimeError('Enable assertions')
def read(n):
 with open(n+'.csv',encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def output(n,h,rows):
 f=io.StringIO();w=csv.writer(f,lineterminator='\n');w.writerow(h.split());w.writerows(rows)
 p=Path(n+'.csv');b=f.getvalue().encode('utf-8-sig')
 if '--generate'in sys.argv:p.write_bytes(b)
 else:assert p.read_bytes()==b,n
def avg(z):return sum(z,Fr(0))/len(z)
def pp(z):return ''if z is None else f'{float(100*z):.8f}'
def sign(z):return (z>0)-(z<0)
U=tuple(range(1,84));R={int(r['row']):r for r in read('source/ranks')}
H={int(r['ordinal_in_comparison']):r for r in read('source/ordinals')}
J={i:int(q['ordinal_in_export_with_this_ID'])for i,q in H.items()}
s76=tuple(i for i in U if H[i]['kept_in_compatible_76']=='1')
s64=tuple(i for i in s76 if H[i]['name_literal']==H[i]['input_field_literal']=='1')
foreign=set(i for i in s64 if J[i]not in s64)
assert foreign=={44,69}and set(J[i]for i in s76)==set(s76)
prior_foreign={J[i]for i in s76 if i not in s64 and J[i]in s64}
assert prior_foreign=={46,81}
samples={'strict64':s64,'recon76':s76,'all83':U,'omit2':tuple(i for i in s64 if i not in foreign),'omit_prior':tuple(i for i in s64 if i not in prior_foreign),'omit4':tuple(i for i in s64 if i not in foreign|prior_foreign)}
inside={r['doi']for r in read('source/reference')}
source={i:R[i]['source']for i in U};method={i:R[i]['method']for i in U}
X={i:[int(R[i][k])for k in ['y','position','keyed','bayes']]for i in U}
def doi(i):return source[i].startswith('10.')
def inner(i,j):return doi(i) and source[i]==source[j] and method[i]==method[j]
def grade(i,j):
 s=[sign(a-b)for a,b in zip(X[i],X[j])]
 return tuple(1+s[0]*d for d in s[1:])
V={(i,j):grade(i,j)for i,j in combinations(U,2)if X[i][0]!=X[j][0]}
def totals(p):
 return tuple(sum(v)for v in zip(*[V[t]for t in p]))if p else (0,0,0)
def means(p):
 return tuple(Fr(n,2*len(p))for n in totals(p))
def table(z):
 a=defaultdict(list)
 for i in z:a[source[i]].append(i)
 return a
def scope(z):return [(i,j)for i,j in combinations(z,2)if (i,j)in V]
def sig(v):
 h=abs(sum(v));d=[q for q in v if q]
 return Fr(sum(abs(sum(a*b for a,b in zip(d,k)))>=h for k in product((-1,1),repeat=len(d))),2**len(d))
