"""Standalone set-based check of the lead result. No imports from other analyses."""
from pathlib import Path
from collections import defaultdict,Counter
from itertools import combinations
from statistics import median
import csv,hashlib
if not __debug__:raise RuntimeError('Assertions required')
def read(s):
 with Path(s+'.csv').open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
Z=read("source/strata");D=read("source/papers");Y=read("source/equal");L=read("source/multiple")
assert list(map(lambda r:int(r['row']),Z))==list(range(1,641))
assert len({r['row']for r in D})==403 and len(Y)==85
cohorts=defaultdict(set);known=defaultdict(set)
for r in D:
 cohorts[r['doi'],r['method']].add(int(r['row']))
for r in D+L:known[r['doi']].add(int(r['row']))
assert len(known)==58 and len(set.union(*known.values()))==405
ties={(int(r['i']),int(r['j']))for r in Y}
G={int(r['row']):int(r['stratum']) for r in Z}
quota=[Counter(G[int(r['row'])] for r in Z if int(r['a'])==a) for a in range(3)]
tests=[{int(r['row']) for r in Z if int(r[q])==b}for q in 'abc' for b in range(3)]
for t,s in enumerate(tests):assert Counter(G[i]for i in s)==quota[t%3]
obs={};gaps=0;allpairs=set();source=set()
for (d,m),u in cohorts.items():
 for pair in combinations(sorted(u),2):
  allpairs.add(pair)
  if pair in ties:continue
  blocks=[s for s in tests if set(pair)<=s]
  if not blocks:gaps+=1;continue
  least=min(len(known[d]-s)for s in blocks)
  can=any(not(Counter(G[x]for x in known[d])-q)for q in quota)
  obs[pair]=(least,can)
  if least==0:source.add(d)
assert len(allpairs)==2564 and ties<=allpairs
assert len(obs)==1658 and gaps==821 and len(source)==5
dist=[s for s,c in obs.values()]
assert [sum(x>=k for x in dist)for k in (1,5,10,20)]==[1649,1494,1126,332]
assert dist.count(0)==9 and median(dist)==12 and sum(not c for x,c in obs.values())==1144
tab=read('exposure')
assert len(tab)==len(obs) and {(int(r['i']),int(r['j'])):(int(r['train405']),int(r['floor405'])==0) for r in tab}==obs
A=read('paper_linked');W=[{int(r['row'])for r in A if int(r['s1'])==a}for a in range(3)]
assert len(A)==640 and set.union(*W)==set(G) and list(map(len,W))==[214,213,213]
assert all(sum(v<=s for s in W)==1 for v in known.values())
assert sum(sum((q-Counter(G[i]for i in s)).values())for q,s in zip(quota,W))==77
print('Source audit passed: 9 / 1658 in 5 sources. New allocation: 58 sources, 77 units.')
