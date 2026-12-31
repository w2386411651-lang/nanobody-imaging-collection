"""Read the published Fig. 1 image; no biological parameters are inferred."""
import sys,os
sys.path.insert(0,os.path.abspath('../../.research-deps'))
from pathlib import Path
from pypdf import PdfReader
import hashlib,csv
import numpy as np
locations=['source','../21_transfer/source','../nanobody_transfer_20261228/source']
src=Path(sys.argv[1]) if len(sys.argv)>1 else next(Path(d)/'PMC13843613.1.pdf'for d in locations if (Path(d)/'PMC13843613.1.pdf').is_file())
assert hashlib.sha256(src.read_bytes()).hexdigest()=='61965e311ba14f018c113165c6a7849c0ddd6cfabe320b161eba1beb2459e787'
im=PdfReader(src).pages[6].images[0].image
assert im.size==(2083,589) and im.mode=='L'
a=np.asarray(im,dtype=float)
# x-origin; y-zero row; pixels/decade; first log; label cutoff; x-span; marker x.
cfg={
 'ben_A':(89.25,493.75,138.8,-2,335,99,496,[89,145,186,211,228,283,325,349,367,422,506]),
 'ben_B':(813.5,490.,113.1,-3,1068,868,1302,[814,927,972,1006,1026,1040,1085,1119,1139,1153,1198,1266,1311]),
 'ben_C':(1523.75,486.25,150.,-3,1777,1562,2025,[1524,1674,1734,1779,1806,1824,1884,1929,1956,1974,2034])
}
def scan(key,cut=210,r=8):
 x0,y0,s,l,stop,L,H,m=cfg[key]
 for x in range(L,H+1):
  if min(abs(x-i)for i in m)<=r:continue
  top=225 if x<=stop else 140
  q=np.flatnonzero(a[top:int(y0)-3,x]<cut)+top
  if not (1<=len(q)<=5 and q[-1]-q[0]+1==len(q)) or q[-1]>=int(y0)-4:continue
  if np.min(a[q,x])>150:continue
  ctr=np.average(q,weights=255-a[q,x])
  yield x-x0,y0-ctr,len(q)
def extract(key,cut,r):
 return [(round(float(x),4),round(float(y),8))for x,y,w in scan(key,cut,r)]
if __name__=='__main__':
 from certify import Profile,data,dump
 import csv
 base=data()
 rec={};B={};rows=[]
 for key in cfg:
  groups={}
  for cut in (150,180,210,235):
   for rad in (8,10,12):
    groups[f'{cut}_{rad}']=extract(key,cut,rad)
  groups['all']=sorted(set().union(*groups.values()))
  for tag,pairs in groups.items():
   name=key+'_'+tag
   x,y=map(list,zip(*pairs))
   v=rec[name]=dict(x=x,y=y,e=2,decade=cfg[key][2])
   if tag=='210_8':assert v==base[key]
   p=Profile(v)
   b=B[name]={m:p.bracket(2,m=='unit')for m in ('hill','unit')}
   row=[name,len(x),*[b[m][k]for m in ('hill','unit')for k in ('lo','hi')]]
   for n in (1,2,3,4):
    for m in ('hill','unit'):
     r=b[m];row.append('fit' if r['hi']<=n else 'excluded' if r['lo']>=n else 'unknown')
   rows.append(row)
   print(*row[:6],flush=True)
 dump('source/masks.json',rec)
 dump('masks_bounds.json',B)
 with open('masks.csv','w',newline='',encoding='utf8')as f:
  csv.writer(f,lineterminator='\n').writerows([['id','n','hill_lo','hill_hi','unit_lo','unit_hi',*[m+str(n)for n in range(1,5)for m in ('hill','unit')]],*rows])
