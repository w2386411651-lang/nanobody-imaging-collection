"""Source membership construction without scores. Original row numbers are one-based."""
from collections import Counter,defaultdict
import csv,sys,io,hashlib
from pathlib import Path
if not __debug__:raise RuntimeError('Assertions required')
def read(s):
 with open(s+'.csv',encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def out(s,h,data):
 b=io.StringIO();w=csv.writer(b,lineterminator='\n');w.writerow(h.split());w.writerows(data)
 p=Path(s+'.csv');v=b.getvalue().encode('utf-8-sig')
 if '--generate'in sys.argv:p.write_bytes(v)
 else:assert p.read_bytes()==v,s
U=range(1,641)
Z=read('source/strata')
G={int(r['row']):int(r['stratum']) for r in Z}
F={int(r['row']):tuple(int(r[k])for k in 'abc')for r in Z}
link={int(r['row']):int(r['s1'])for r in read('source/paper_linked')}
assert hashlib.sha256(Path('source/paper_linked.csv').read_bytes()).hexdigest()=='a12a3f94b6cf5a7c5b224536af3abf0559d52d026e98122ceb308fd40f78a991'
paper=defaultdict(set);D=read('source/papers')
for r in D+read('source/multiple'):paper[r['doi']].add(int(r['row']))
Q={k:v for k,v in enumerate(paper.values(),1)}
I=sorted(set.union(*paper.values()))
method={int(r['row']):r['method']for r in D}
pool=[set(x)for x in paper.values()];src={}
while pool:
 x=pool.pop()
 while any(x&y for y in pool):
  i=next(i for i,y in enumerate(pool)if x&y);x.update(pool.pop(i))
 for i in x:src[i]=min(x)
assert len(I)==405 and len(set(src.values()))==56
def key(i,mode):
 if mode=='old':return F[i]
 if mode=='stratum':return F[i]+(G[i],)
 if mode=='method':return F[i]+(method[i],)
 if mode=='both':return F[i]+(method[i],G[i])
 if mode=='new':return F[i]+(link[i],)
 raise ValueError(mode)
def cells(mode):
 b=defaultdict(list)
 for i in I:
  if mode in ('method','both')and i not in method:continue
  b[key(i,mode)].append(i)
 return b
def stats(mode):
 for k,v in sorted(cells(mode).items()):
  c=Counter(src[i]for i in v);m=max(c.values())
  yield [mode,'-'.join(map(str,k)),len(v),len(c),m,max(0,2*m-len(v)),sum(n>len(c)-1 for n in c.values())]
if __name__=='__main__':
 for mode in ['old','stratum','method','both','new']:
  S=list(stats(mode));print(mode,len(S),sum(r[2]for r in S),sum(r[5]for r in S),sum(r[6]for r in S),sum(bool(r[5])for r in S),[r for r in S if r[5]][:6])
printcap=None
