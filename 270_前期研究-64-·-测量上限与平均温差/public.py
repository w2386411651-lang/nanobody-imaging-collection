from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from math import sqrt, comb, ceil
import csv
def read(name):
    with open(name+'.csv',encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(name,rows):
    with open(name+'.csv','w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        for r in rows:w.writerow({k:f'{float(v):.9f}' if isinstance(v,(F,float))else v for k,v in r.items()})
def hist(k):
    return [(int(r['left']),int(r['right']),int(r['count'])) for r in read('source/hist') if r['endpoint']==k and int(r['count'])]
X=hist('m1')
Y=hist('size')[:-1]
assert hist('size')[-1]==(95,100,81)
def expand(B,j):return [b[j]for b in B for _ in range(b[2])]
xl,xu,yl,yu=[expand(B,j)for B in (X,Y)for j in (0,1)]
assert len(xl)==175 and len(yl)==98
Sx0,Sx1=F('11943.432'),F('11943.433')
Sy0,Sy1=F('13706.298'),F('13706.299')
Qx0,Qx1=F('825318.296'),F('825318.297')
def lowysum(d):return Sy0-81*95-sum(yu[d:])
def highysum(d):return Sy1-81*95-sum(yl[:98-d])
def cells():
    for n in range(173,176):
        for d in range(n-81,99):yield n,d,n-d
