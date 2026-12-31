"""Aggregate-only independent audit of Hughes et al. 2025, Fig. 3 / Supplement 2.
Do not align participants across figures. All marks remain in memory.
Python 3.12, numpy, Pillow, pdfplumber and pypdf. Run without -O.
"""
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
from collections import Counter
from itertools import combinations, permutations
from hashlib import sha256
import sys
import pdfplumber
from pypdf import PdfReader
from PIL import Image
import numpy as np
if not __debug__:raise ValueError('Run without -O')
D=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'inputs'
PDF=D/'PMC12081918.pdf'
DOC=D/'uk.docx'
assert sha256(PDF.read_bytes()).hexdigest()=='eaf5ddc892e0becc092e792c98a7a5578e88ca8a6c2b5d0c29ab70b6294961f2'
assert sha256(DOC.read_bytes()).hexdigest()=='282a71761bedac75d4b1fc858b6e607ca352bcaeb2fe2b4d95fe5930d3fc649e'
images=PdfReader(PDF).pages[5].images
def fig(i):
 return np.array(images[i].image.convert('RGB'))
with ZipFile(DOC) as f:
 b=np.asarray(Image.open(BytesIO(f.read('word/media/image2.jpeg'))).convert('RGB'))
a=fig(2)
assert a.shape==(495,329,3) and b.shape==(580,1392,3)

def scan(a,box,threshold,w,d,limit=500):
 x0,y0,x1,y1=box
 mask=threshold(*np.moveaxis(a[y0:y1,x0:x1,:].astype(int),-1,0))
 t=np.pad(mask.cumsum(0).cumsum(1),((1,0),(1,0)))
 s=t[w:,w:]-t[:-w,w:]-t[w:,:-w]+t[:-w,:-w]
 pts=[]
 while s.max()>=limit:
  y,x=np.unravel_index(s.argmax(),s.shape)
  pts.append((x0+x+(w-1)/2,y0+y+(w-1)/2,int(s[y,x])))
  s[max(0,y-d):y+d+1,max(0,x-d):x+d+1]=0
 return pts

rb=scan(a,(185,60,279,399),lambda r,g,b:(b>210)&(r>125)&(g<86),9,6,65)
nb=scan(a,(80,270,135,359),lambda r,g,b:(b>170)&(r<97)&(g<110),8,6,48)
rt=scan(b,(275,231,360,495),lambda r,g,b:(r>198)&(b>188)&(g<80),6,6,26)
nt=scan(b,(182,290,250,495),lambda r,g,b:(r<80)&(b>130)&(g<98),6,5,20)
tc=scan(b,(660,144,1228,462),lambda r,g,b:(b>70)&(b-r>55)&(g-r>15),11,8,95)+scan(b,(660,144,1228,462),lambda r,g,b:(r>68)&(b>24)&(r-g>67)&(g<59),11,8,95)

assert [len(x) for x in (rb,nb,rt,nt,tc)]==[10,3,10,3,13]
def audit_rank(p,n):
 obs=tuple(p)+tuple(n)
 def U2(ix):
  return int(sum((2*(x>y)+(x==y)) for j,x in enumerate(obs) for i,y in enumerate(obs) if i in ix and j not in ix))
 actual=U2([10,11,12])
 hits=sum(U2(ix)>=actual for ix in combinations(range(13),3))
 scores=[[2*int(x>y)+int(x==y) for y in n] for x in p]
 print('twice-U out of 60, upper-tail label counts out of 286:',actual,hits)
 return actual,list(map(sum,scores)),list(map(sum,zip(*scores)))
def box(p,n,tol):
 k=np.array([y1-y0 for _,y0,_ in p for _,y1,_ in n])
 return int(np.sum(k>tol*2)),int(np.sum(k<(-tol*2))),int(np.sum(abs(k)<=tol*2))
print('forced win, forced loss, unresolved under separate box allowances')
for rad in [1,2,3,4]:
 print('extra pixels',rad,box(rb,nb,rad),box(rt,nt,rad))
assert box(rb,nb,4)==(25,4,1) and box(rt,nt,4)==(14,6,10)
# Integer-percentage TPS reading. The half-pixel origin agrees with
# the rounded published means and the frequency distribution in S2b.
tps=lambda p:[int(round((482.5-y)/2.305)) for x,y,z in p]
pr,nr=tps(rt),tps(nt)
assert Counter(pr+nr)==Counter(round(float((x-682)/5.21)) for x,y,z in tc)
assert (sum(pr),sum(nr),np.median(pr),np.median(nr))==(424,70,28.5,0)
print('TPS nominal')
t=audit_rank(pr,nr)
assert t[0]==42
for sig in (-1,0,1):
 # The one unresolved cross-group imaging pair near the upper
 # nonresponse whisker. Enumerate its three orderings.
 print('Imaging, unresolved pair order',sig)
 rr,nn=([-y if abs(y-300)>1 else -300+shift for x,y,z in p]
          for p,shift in [(rb,sig),(nb,0)])
 u=audit_rank(rr,nn)
 assert u[0]==51+sig
 for i,q in [(1,54),(2,40)]:
  d=[u[0]-x-t[0]+y for x in u[i] for y in t[i]]
  print('Deletion conditional on class',i,'contrast range numerators',min(d),max(d),'denominator',q)
 # Unknown pairing among nonresponders, with all permutations allowed.
 print('worst nonresponder deletion per permutation, numerator counts',
       dict(Counter(min(u[0]-x-t[0]+y for x,y in zip(u[2],P)) for P in permutations(t[2]))))

# Independent aggregate verification. Figure 3b is drawn as PDF vector curves.
with pdfplumber.open(PDF) as f:
 p=f.pages[5]
 bar=max([q for q in p.lines if q['x0']>300 and q['top']<150 and q['height']>80],key=lambda q:q['height'])
 zero=max(p.lines,key=lambda q:q['width'])
 pts=[q for q in p.curves if abs(q['width']-2.48)<.02 and q['top']<160]
 x=np.array([(q['x0']+q['width']/2-zero['x0'])*5/zero['width'] for q in pts])
 y=np.array([(zero['top']-q['top']-q['height']/2)*200/bar['height'] for q in pts])
assert len(x)==13
assert round(np.corrcoef(x,y)[0,1],2)==-.73
assert sum(abs(a-b)<1e-8 for a,b in combinations(x,2))==1
# No alignment to patient histories. Enumerate class counts satisfying
# the published group summaries on the unordered imaging score multiset.
for allowance in [.005,.01,.04,.08]:
 count=Counter()
 for c in combinations(range(13),3):
  NR=np.array([i in c for i in range(13)])
  metrics=np.array([np.mean(x[NR]),np.mean(x[~NR]),np.median(x[NR]),np.median(x[~NR]),min(x[NR]),max(x[NR])])
  if np.all(np.abs(metrics-[2.02,3.19,1.92,3.31,1.87,2.28])<=allowance):
   delta=x[~NR,None]-x[None,NR]
   count[int(np.sum(2*(delta>1e-8)+(np.abs(delta)<=1e-8)))]+=1
 print('Group constraints on unordered marginal, allowance',allowance,'twice-U count',dict(count))
 assert dict(count)=={51:2}
# Waterfall bar lengths on the original embedded raster.
w=fig(1).astype(int)
mask=(w[:,:,2]-w[:,:,1]>40)&(w[:,:,2]>75)
def runs(mask):
 k=np.nonzero(mask)[0]
 return [q for q in np.split(k,np.where(np.diff(k)>1)[0]+1) if len(q)>10]
cs=runs(mask.sum(0)>=7)
assert len(cs)==13
heights=[]
for c in cs:
 ys=np.nonzero(mask[:,c].sum(1)>len(c)/2)[0]
 end=ys.max() if ys.max()-121>121-ys.min() else ys.min()
 heights.append((121-end)/2.35)
sx=np.array([a for a,b,z in tc])
sy=np.array([(240-b)/2.32 for a,b,z in tc])
assert round(np.corrcoef(sx,sy)[0,1],2)==-.46
def ub(z,c,e):
 a=np.array(z)
 return (int(np.sum(a<=c-e)),int(np.sum(a<=c+e)))
for label,z in [('3a',heights),('3b',y),('S2b',sy)]:
 print(label,'mean ordinate',round(float(np.mean(z)),3),'<=-25 nominal',ub(z,-25,0),'and +/-2 percentage points',ub(z,-25,2),'<=-20 +/-2 points',ub(z,-20,2))
assert ub(heights,-25,0)==(10,10)
assert ub(heights,-20,2)==(11,11) and ub(y,-20,2)==ub(sy,-20,2)==(8,8)
print('PASS. Figure 3a and continuous scatterplots cannot be assumed to encode the same ordinate.')
