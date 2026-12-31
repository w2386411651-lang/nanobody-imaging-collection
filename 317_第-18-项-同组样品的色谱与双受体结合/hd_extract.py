"""Read the full-size publisher PNG at the same section as the PDF."""
import csv, hashlib
from pathlib import Path
from PIL import Image
import numpy as np
f=Path('inputs/mdpi.png')
assert hashlib.sha256(f.read_bytes()).hexdigest()=='bc8c9cc568d50b4220f53030b79df224d92201956f6eea64c3d6e5c627af357d'
a=np.asarray(Image.open(f))
assert a.shape==(2501,4053,3)
g=sum(a[:,:,i]//3 for i in range(3))
def runs(v):
 ix=np.where(v)[0]
 return [(int(r[0]),int(r[-1]))for r in np.split(ix,np.where(np.diff(ix)>1)[0]+1)if len(r)]
out=[]
for j,bx in enumerate((1656,2208,2754,3308)):
 for i,y in enumerate(((1651,1988,2330)if j<2 else (1650,1992,2332))):
  label=('A'if j<2 else 'B')+'037'[i]+('ab'[j%2])
  ticks=np.array([y-296+(l+r)/2 for l,r in runs(g[y-296:y+4,bx-10:bx-4].min(1)<193)][-8:])
  m,c=np.polyfit(np.arange(130,-11,-20),ticks,1)
  err=max(abs(c+m*np.arange(130,-11,-20)-ticks))
  assert err<1.6
  x=bx+147
  for threshold in [195,220,235]:
   arr=a[y-280:y-16,x-4:x+5]
   ls=[(l+y-280,h+y-280)for l,h in runs(arr.mean(2).min(1)<threshold)]
   def emit(name,bands):
    if not bands:return
    out.append([label+name,threshold,bx,x,' '.join(map(str,ticks)),round(float(c),6),round(float(-m),7),round(float(err),4),min(b[0]for b in bands),max(b[1]for b in bands)])
   def section(lo,hi):return [r for r in ls if lo<=(sum(r)/2-c)/m<=hi]
   emit('E',ls[:1])
   if j%2==0:
    lo,mid,hi=[[(47,74,96),(46,73,94),(44,69,93)],[(44,73,98),(40,66,96),(31,57,90)]][j//2][i]
    emit('L',section(lo,mid));emit('D',section(mid,hi))
   if label=='A0b':
    emit('U',section(21,36));emit('J',section(11,21))
with open('hd.csv','w',encoding='utf8',newline='')as f:
 w=csv.writer(f,lineterminator='\n');w.writerow('id cut axis x ticks zero scale residual top bottom'.split());w.writerows(out)
print('Cross-check',len(out),'bands')
