"""Read lower three traces from Figure 5C in both rasterizations."""
import csv,hashlib
from pathlib import Path
import numpy as np
from PIL import Image
from extract import ref,load,runs
more=list(range(50,106,5))
def write(dest='additional.csv',pdf=None):
 rows=[]
 for kind in ('pdf','png'):
  if kind=='pdf':
   if pdf is None:continue
   from pypdf import PdfReader
   assert hashlib.md5(pdf.read_bytes()).hexdigest()=='83fbf2cead3a8a9dc4a02c7bb35891e1'
   a=np.vstack([np.asarray(p.image.convert('RGB')) for p in PdfReader(pdf).pages[10].images])
   axes={r['id']:r for r in load('axes.csv')};unit=1
  else:
   a=np.asarray(Image.open(ref()/'inputs/mdpi.png'))
   axes={r['id'][:3]:r for r in load('hd.csv')};unit=2
  for tag in ('B3a','B7a'):
   ax=axes[tag];z=float(ax['zero']);u=float(ax['scale'])
   lo,m,n,hi=(14,40,66,96)if tag=='B3a'else (12,31,57,90)
   for d in [*range(-10,-4),0,*range(10,40),*more]:
    x=int(ax['x'])+unit*d;y=round(z-129*u)
    ink=a[y:round(z+2),x-2*unit:x+2*unit+1,:3].mean(axis=2).min(axis=1)<220
    prior=None
    for name,l,h in [('R',lo,m),('L',m,n),('D',n,hi)]:
     v=[(y+b,y+e)for b,e in runs(ink)if l<=(z-y-(b+e)/2)/u<h]
     if not v:print('missing',kind,tag,d,name);continue
     top=min(t for t,b in v);bottom=max(b for t,b in v)
     assert prior is None or bottom+1<prior
     prior=top
     rows.append([kind,tag+name,d,220,2,x,z,u,top,bottom])
 with open(dest,'w',encoding='utf8',newline='')as f:
  w=csv.writer(f,lineterminator='\n');w.writerow('src key off cut radius cx zero scale top bottom'.split());w.writerows(rows)
if __name__=='__main__':write(pdf=ref()/'inputs/article.pdf')
