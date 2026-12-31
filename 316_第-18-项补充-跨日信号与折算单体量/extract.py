"""Extract the same set of predesignated horizontal sections at the two render sizes."""
import csv,hashlib
from pathlib import Path
from PIL import Image
import numpy as np
def ref():
 for name in ('source','../nanobody_independent_20261228','../18_independent'):
  if (Path(name)/'axes.csv').is_file():return Path(name)
 raise FileNotFoundError('see README.md for input files')
def load(name):
 with open(ref()/name,encoding='utf8')as f:return list(csv.DictReader(f))
def runs(v):
 ix=np.where(v)[0]
 return [(int(r[0]),int(r[-1]))for r in np.split(ix,np.where(np.diff(ix)>1)[0]+1)if len(r)]
def extract():
 img=ref()/'inputs/mdpi.png'
 assert hashlib.sha256(img.read_bytes()).hexdigest()=='bc8c9cc568d50b4220f53030b79df224d92201956f6eea64c3d6e5c627af357d'
 a=np.asarray(Image.open(img))
 old={r['id']:r for r in load('axes.csv')}
 full={r['id'][:3]:r for r in load('hd.csv')}
 prior=load('bands.csv')
 rows=[]
 want=[-10,-9,-8,-7,-6,-5,0]+list(range(10,40))
 for r in prior:
  panel=r['panel'];t=r['trace'];d=int(r['offset'])
  if d not in want:continue
  if panel[-1]=='a' and t not in ('L','D'):continue
  if panel[-1]=='b' and ((panel[1]=='0' and t not in ('J','U'))or(panel[1]!='0'and t!='E')):continue
  ax=old[panel]
  rows.append(['pdf',panel+t,d,r['cut'],r['radius'],int(ax['x'])+d,ax['zero'],ax['scale'],r['top'],r['bottom']])
 for label,ax in full.items():
  z=float(ax['zero']);scale=float(ax['scale']);ctr=int(ax['x'])
  for cut,radius in [(220,2),(195,2),(235,2),(220,1),(220,3)]:
   for d in want:
    x=ctr+d*2;start=round(z-129*scale)
    arr=a[start:round(z+4),x-2*radius:x+2*radius+1,:].astype('int32')
    bands=[(l+start,h+start)for l,h in runs(arr.mean(2).min(1)<cut)]
    def select(lo,hi):return [b for b in bands if lo<=(z-sum(b)/2)/scale<=hi]
    def emit(t,bb):
     if bb:rows.append(['png',label+t,d,cut,radius,x,ax['zero'],ax['scale'],min(r[0]for r in bb),max(r[1]for r in bb)])
    if label[-1]=='a':
     lo,mid,hi={'A0':(47,74,96),'A3':(46,73,94),'A7':(44,69,93),
        'B0':(44,73,98),'B3':(40,66,96),'B7':(31,57,90)}[label[:2]]
     emit('L',select(lo,mid));emit('D',select(mid,hi))
    elif label[1]!='0':emit('E',bands[:1])
    elif label=='A0b':
     emit('J',select(11,21));emit('U',select(21,36))
    else:
     for t,l,h in [('U',43,88),('J',27,64)]:
      def colored(b):
       r,g,v=arr[b[0]-start:b[1]-start+1].transpose(2,0,1)
       return (np.minimum(r,v)-g if t=='U'else np.minimum(r-g,g-v)).max()>=12
      emit(t,[b for b in select(l,h)if colored(b)])
 return rows
def write(dest):
 rows=extract()
 with open(dest,'w',encoding='utf8',newline='')as f:
  w=csv.writer(f,lineterminator='\n');w.writerow('src key off cut radius cx zero scale top bottom'.split());w.writerows(rows)
 print(len(rows),'line measurements')
if __name__=='__main__':write('readings.csv')
