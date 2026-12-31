"""Fixed, anonymous archive numbers. Losses in hundredths of a degree."""
import csv,math,itertools
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict,Counter
from math import sqrt,comb
from statistics import mean
def read(n):
 with Path(n+'.csv').open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def fmt(x):return f'{float(x):.12f}' if type(x)in(F,float)else x
def out(n,head,rows):
 with Path(n+'.csv').open('w',encoding='utf-8',newline='')as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(head.split());w.writerows([fmt(v)for v in r]for r in rows)
def cents(x):
 v=F(x)*100;assert v.denominator==1
 return int(v)
models=['first','final','printed','jan','july']
pairs=[('first','final'),('final','jan'),('final','printed'),('final','july')]
data=read('source/scores83')
for r in data:
 for m in ['actual',*models]:r[m]=cents(r[m])
G=defaultdict(list)
for r in data:G[r['group']].append(r)
G=dict(G)
D={a:g for a,g in G.items()if a.startswith('D')}
M={a:g for a,g in D.items()if len(g)>1}
U={a:g for a,g in G.items()if a.startswith('U')}
assert [len(data),len(D),len(M),sum(map(len,D.values())),sum(map(len,M.values())),sum(map(len,U.values()))]==[83,14,9,70,65,13]
def loss(r,m):return abs(r[m]-r['actual'])
def difference(r,a,b):return loss(r,a)-loss(r,b)
def size(g):return sum(map(len,g.values()))
def average(v):return F(sum(v),len(v))
