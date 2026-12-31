"""Re-read Figure 5C from the article PDF. Run in a working copy with inputs/article.pdf."""
import csv,hashlib
from pathlib import Path
import numpy as np
from PIL import Image
from pypdf import PdfReader
pdf=Path('inputs/article.pdf')
assert hashlib.md5(pdf.read_bytes()).hexdigest()=='83fbf2cead3a8a9dc4a02c7bb35891e1'
p=PdfReader(pdf).pages[10]
a,b=[q.image.convert('RGB')for q in p.images]
assert a.size==(2106,888)and b.size==(2106,442)
im=np.vstack([np.asarray(a,int),np.asarray(b,int)])
gray=im.mean(2)
def runs(mask):
 idx=np.where(mask)[0]
 return [(int(r[0]),int(r[-1]))for r in np.split(idx,np.where(np.diff(idx)>1)[0]+1)if len(r)]
def write(fn,d):
 with open(fn,'w',encoding='utf8',newline='')as f:
  w=csv.DictWriter(f,fieldnames=list(d[0]),lineterminator='\n')
  w.writeheader();w.writerows(d)
# x-coordinate of the y-axis and the tick for 100s; rough origin only for locating ticks
panels={}
for j,(axis,x)in enumerate([(844,917),(1120,1194),(1393,1466),(1670,1743)]):
 for k,y in enumerate([887,1055,1225]):
  name=('A'if j<2 else 'B')+str([0,3,7][k])+('a'if j%2==0 else 'b')
  start=y-132
  tick=np.array([start+(l+h)/2 for l,h in runs(gray[start:y+13,axis-5:axis-1].min(1)<190)])
  assert len(tick)==8
  scale,zero=np.polyfit(np.arange(130,-11,-20),tick,1)
  er=float(max(abs(np.arange(130,-11,-20)*scale+zero-tick)))
  assert er<.8 and .98<-scale<1.03
  panels[name]=dict(id=name,axis=axis,x=x,ticks=' '.join(map(str,tick)),zero=round(float(zero),6),scale=round(-float(scale),7),resid=round(er,4))
write('axes.csv',list(panels.values()))
def candidates(p,off,level=220,radius=2):
 # collect all ink across the window. Pixel values remain in the original coordinate system.
 x=p['x']+off;z=p['zero'];u=p['scale']
 start=round(z-129*u);end=int(z+2)
 v=im[start:end,x-radius:x+radius+1]
 mask=(v.mean(2)<level)
 bands=[]
 for l,h in runs(mask.any(axis=1)):
  sub=v[l:h+1]
  r,g,b=sub.transpose(2,0,1)
  colors=[int(s.max())for s in [g-np.maximum(r,b),b-np.maximum(r,g),np.minimum(r,b)-g,np.minimum(r-g,g-b)]]
  bands.append((start+l,start+h,*colors))
 return bands
def select(p,d,level=220,w=2):
 allbands=candidates(p,d,level,w)
 label=p['id'];z=p['zero'];u=p['scale']
 def height(bb):return (z-(bb[0]+bb[1])/2)/u
 def window(l,h):
  return [v for v in allbands if l<=height(v)<=h]
 out={}
 def pick(n,arr):
  if arr:out[n]=(min(k[0]for k in arr),max(k[1]for k in arr),*[max(k[h]for k in arr)for h in range(2,6)])
 if label[-1]=='a':
  # isolated lower families. A0 has no identifiable lowest red trace.
  group=label[:2]
  cut={'A0':(47,74,96),'A3':(46,73,94),'A7':(44,69,93),
       'B0':(44,73,98),'B3':(40,66,96),'B7':(31,57,90)}[group]
  pick('L',window(*cut[:2]));pick('D',window(*cut[1:]))
 else:
  if label=='A0b':
   pick('U',window(21,36));pick('J',window(11,21))
  if label=='B0b':
   # A mixed band is not assigned to a single color. Include every pixel of the cluster.
   for key,l,h,idx in [('U',43,88,4),('J',27,64,5)]:
    pick(key,[b for b in window(l,h)if b[idx]>=12])
 if allbands:pick('E',allbands[:1])
 return out
rows=[]
for level,radius in [(220,2),(195,2),(235,2),(220,3),(220,1)]:
 for p in panels.values():
  for off in range(-10,40):
   for k,v in select(p,off,level,radius).items():
    rows.append(dict(panel=p['id'],offset=off,cut=level,radius=radius,trace=k,top=v[0],bottom=v[1],green=v[2],blue=v[3],purple=v[4],orange=v[5]))
write('bands.csv',rows)
print('Axes',len(panels),'segments',len(rows))
