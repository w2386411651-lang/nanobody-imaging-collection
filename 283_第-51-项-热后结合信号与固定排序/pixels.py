"""Extract vertical spans of the blue marks on an unmodified article figure."""
from PIL import Image
import numpy as np,hashlib
import csv
from pathlib import Path
f=Path('inputs/fig2.png')
assert hashlib.sha256(f.read_bytes()).hexdigest()=='80d00f7684ec69fea1fe8bcda07352d23718796c90571fded6ad7cb9dd33603b'
t=np.asarray(Image.open(f).convert('RGB'))[3500:]
def runs(idx):
 return [(int(r[0]),int(r[-1])) for r in np.split(idx,np.where(np.diff(idx)>1)[0]+1)if len(r)]
def spans(panel,mid,dx=4,cutoff=64,n=2):
 w=t[360:1178,int(mid-dx):int(mid+dx+1)].astype(int)
 r,g,b=w.transpose(2,0,1)
 return runs(np.where(((b-r>cutoff)&(g-r>16)&(b>124)).sum(1)>=n)[0]+3860)
xs={'G':[382.5,577.5,773,967.5,1162,1356.5,1551.5,1747],'H':[2362.5,2622,2882,3142.5,3402,3662],'I':[4300,4559.5,4819,5078.5,5338.5,5598]}

def intervals(panel,pos):
 u=spans(panel,xs[panel][pos-1])
 return u
def go():
 with open('source/bands.csv','w',newline='')as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(['panel','pos','x','block','first','last'])
  for p in xs:
   for j,x in enumerate(xs[p],1):
    for i,(a,b)in enumerate(spans(p,x),1):w.writerow([p,j,x,i,a,b])
 with open('source/strip.csv','w',newline='')as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(['width','cutoff','support','Lfirst','Llast','Bfirst','Blast'])
  for d in range(3,13):
   for h in (48,56,64,72,80):
    for n in (1,2,3):
     u=spans('G',xs['G'][5],d,h,n)
     # Midpoint lies in a wide white region separating the two blue groups.
     assert len(u)>=2 and all(b<4350 or a>4350 for a,b in u)
     v=[a for a,b in u if b<4350];q=[b for a,b in u if b<4350]
     r=[a for a,b in u if a>4350];s=[b for a,b in u if a>4350]
     w.writerow([d,h,n,min(v),max(q),min(r),max(s)])
 black=np.max(t,axis=2)<90
 with open('source/axes.csv','w',newline='')as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(['panel','level','left','right'])
  for x,p in zip((285,2234,4171),'GHI'):
   y=runs(np.where(black[:,x-24:x-4].sum(1)>16)[0]+3500)
   assert len(y)==4
   for k,(a,b)in enumerate(y):w.writerow([p,(3-k)*(30 if p=='I' else 50),a,b])
if __name__=='__main__':go()
