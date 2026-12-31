"""Freeze the historic criterion before examining panel F. No F data are read."""
import csv,hashlib,itertools
from pathlib import Path
from fractions import Fraction as Q
def inp(n):return list(csv.DictReader(Path(n).read_text(encoding="utf-8-sig").splitlines()))
def put(n,head,r):
 with Path(n).open('w',newline='',encoding='utf8')as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(head.split());w.writerows(r)
labels=('LS','LD','BS','BD')
allorders=tuple(itertools.permutations(labels))
def make():
 d=inp('source/history.csv')
 g={}
 for x in d:
  p,j,s=x['panel'],int(x['pos']),x['series']
  if s in labels:g.setdefault((p,j),{})[s]=(Q(x['pixel_first']),Q(x['pixel_last']))
 assert len(g)==20 and all(len(v)==4 for v in g.values())
 table=[]
 for idx,ordr in enumerate(allorders):
  mx=Q(0)
  for (p,j),v in g.items():
   fac=Q(300,2087)if p=='G'else Q(90 if p=='I'else 150,1044)
   for a,b in itertools.combinations(ordr,2):
    mx=max(mx,(v[b][0]-v[a][1]-4)*fac/2)
  table.append((idx,mx))
 best=min(h for i,h in table)
 assert best==Q(2125,232) and sum(h==best for i,h in table)==2
 put('source/freeze.csv','opaque_id max_loss frozen',[(f'K{i+1:02d}',str(h),int(h==best)) for i,h in table])
if __name__=='__main__':make()
