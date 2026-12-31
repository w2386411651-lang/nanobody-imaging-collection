"""Exact equality case at n=3 within the actual cone. No data inputs."""
from fractions import Fraction as F
from itertools import product,permutations
from math import prod
from scores import dump
x=range(1,5);w=[-4,27,-48,25]
assert all(q*prod(i-j for j in x if i!=j)==6*(i+1)**2 for q,i in zip(w,x))
f=[F(100*i,i+1)for i in x]
s=F(1,10); m=[v+(s if a<0 else -s)for v,a in zip(f,w)]
rows=[[v+d*s for d in (-2,1,1)]for v in m]
assert sum(w)==0 and sum(t*q for t,q in zip(w,f))==0
assert all(sum((v-u)**2 for v in y)==6*s*s for y,u in zip(rows,m))
for y in product(*rows):
 assert 0<y[0]<y[1]<y[2]<y[3]<100 and y[1]-y[0]>y[2]-y[1]>y[3]-y[2]
b=-sum(t*q for t,q in zip(w,m));box=s*sum(map(abs,w)); assert b==box
pair2=F(0)
for M in product(*(sorted(set(permutations(r)))for r in rows)):
 z=[sum(t*q for t,q in zip(w,col))+b for col in zip(*M)]
 pair2=max(pair2,sum(t*t for t in z)/6)
assert b*b/pair2==F(4,3)
dump('sharp.json',dict(x=list(x),w=w,f=list(map(str,f)),rows=[list(map(str,y))for y in rows],
 box_strength=str(b/box),pair_strength_squared=str(b*b/pair2),permutations=3**4))
print(b/box,b*b/pair2)
