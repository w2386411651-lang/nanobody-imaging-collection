from PIL import Image
from pypdf import PdfReader
import numpy as np
from zipfile import ZipFile
from io import BytesIO
from pathlib import Path
def load():
 f=np.array(Image.open('inputs/fig4.png'))[:,:,:3].astype('int16')
 with ZipFile('inputs/suppl.zip')as z:
  p=PdfReader(BytesIO(z.read('antibodies-3267014-supplementary.pdf')))
  s=np.array(p.pages[0].images[2].image).astype('int16')
 return f,s
def runs(v):
 i=np.where(v)[0];return [(int(j[0]),int(j[-1]))for j in np.split(i,np.where(np.diff(i)>1)[0]+1) if len(j)]
def centers(v):return [(l+h)/2 for l,h in runs(v)]
labels=['N','P1','P2','P3','L1','L2','L3']
times=[50,80,100,110,115,125,130,150,200,300,400,500,600,700]
def axes(f,s):
 out={}
 for n,(x,y)in zip(labels,[(295,1207),(324,2595),(350,3959),(328,5388),(113,303),(685,303),(1230,303)]):
  big=n[0]!='L';a=f if big else s;k=10 if big else 4
  yt=[v for v in centers(a[:,x-k].max(1)<175)if y-(1220 if big else 285)<v<y+3]
  xt=[v for v in centers(a[y+k].max(1)<175)if x-10<v<x+(1850 if big else 440)]
  if not big:xt=xt[1::5]
  xx=np.linspace(0,800 if big else 700,len(xt))
  yy=np.arange(len(yt)-1,-1,-1)*(.1 if n=='N'else .05 if big else .02)
  xu,x0=np.polyfit(xx,xt,1);yu,y0=np.polyfit(yy,yt,1)
  xe=max(abs(xu*xx+x0-xt));ye=max(abs(yu*yy+y0-yt))
  out[n]=dict(x0=float(x0),xu=float(xu),y0=float(y0),yu=float(-yu),xe=float(xe),ye=float(ye),xt=xt,yt=yt)
 return out
def ink(f,s,n,q,t,cut=38,seconds=3):
 big=n[0]!='L';a=f if big else s
 x=q['x0']+q['xu']*t
 k=round(q['xu']*seconds)
 start=int(q['yt'][0])-(4 if big else (11 if n=='L1'else 26))
 end=round(q['y0'])-(4 if big else 0)
 z=a[start:end,round(x)-k:round(x)+k+1,:]
 sat=z.max(2)-z.min(2)
 if not big:
  # Exclude the switching marker, only some columns are affected.
  cols=np.arange(round(x)-k,round(x)+k+1)
  sat[:,abs(cols-(q['x0']+q['xu']*120))<=2.35]=0
 r=[(l+start,h+start)for l,h in runs(sat.max(1)>cut)]
 return r

import csv,hashlib,json
def readpanel(f,s,n,q,t,cut,sec):
 r=ink(f,s,n,q,t,cut,sec)
 # Where the original raster joins two traces, both receive the whole band.
 shared=0 if n=='L1'and t==700 else 5 if n=='P2'and t in [50,80,700] else None
 take=6 if shared!=None else 7
 assert len(r)>=take,(n,t,cut,sec,r)
 gaps=[v[0]-u[1]-1 for u,v in zip(r,r[1:])]
 breaks=[-1]+sorted(sorted(range(len(gaps)),key=lambda k:-gaps[k])[:take-1])+[len(r)-1]
 vals=[(r[a+1][0],r[b][1]) for a,b in zip(breaks,breaks[1:])]
 if shared!=None:vals.insert(shared,vals[shared])
 return vals
def write(root=Path('.')):
 for fn,h in [('fig4.png','7a722731b0f649ec5fbdadcbc48c46e4a5903be8c06075a9b9c799570f6dcade'),('suppl.zip','6788d37e99cdebcc9e3742173539e8fd2f7c678f1403549cac2e6f3e60e1bcd4')]:
  assert hashlib.sha256(Path('inputs',fn).read_bytes()).hexdigest()==h
 f,s=load();ax=axes(f,s)
 for n,q in ax.items():
  assert q['xe']<1.5 and q['ye']<1.5
  assert len(q['xt'])==(8 if n.startswith('L')else 5 if n=='P3'else 9)
  assert len(q['yt'])==(12 if n.startswith('L')else 10 if n=='N'else 8)
  for k in ('x0','xu','y0','yu','xe','ye'):q[k]=round(q[k],8)
 (root/'axes.json').write_bytes((json.dumps(ax,indent=2)+'\n').encode())
 with (root/'bands.csv').open('w',newline='')as g:
  w=csv.writer(g,lineterminator='\n')
  w.writerow('panel time rank cut seconds top bottom'.split())
  for cut,sec in [(32,3),(24,3),(40,3),(32,5)]:
   for n,q in ax.items():
    for t in times:
     v=readpanel(f,s,n,q,t,cut,sec)
     for k,(a,b)in enumerate(v):w.writerow([n,t,k+1,cut,sec,a,b])
    # The topmost coloured pixel over the predefined peak neighbourhood,
    # not an extrapolation into columns obscured by a printed switch marker.
    edge=min(b[0]for t in range(105,136)for b in ink(f,s,n,q,t,cut,0))
    w.writerow([n,'edge',1,cut,sec,edge,edge])
if __name__=='__main__':write()
