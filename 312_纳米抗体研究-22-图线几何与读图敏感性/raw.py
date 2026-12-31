"""Independent Fig. 1C re-read from a PDFMiner Flate-decoded stream with integer weights."""
import os,sys,hashlib
sys.path.insert(0,os.path.abspath('../../.research-deps'))
from pathlib import Path
from fractions import Fraction as F
import json,pdfplumber
paths=['source','../21_transfer/source','../nanobody_transfer_20261228/source']
pdf=Path(sys.argv[1])if len(sys.argv)>1 else next(Path(d)/'PMC13843613.1.pdf'for d in paths if (Path(d)/'PMC13843613.1.pdf').is_file())
assert hashlib.sha256(pdf.read_bytes()).hexdigest()=='61965e311ba14f018c113165c6a7849c0ddd6cfabe320b161eba1beb2459e787'
with pdfplumber.open(pdf)as doc:
 g,=[im for im in doc.pages[6].images if im['srcsize']==(2083,589)]
 assert g['bits']==8 and g['name']=='Im0'and 'DeviceGray'in str(g['colorspace'])
 buf=g['stream'].get_data()
assert len(buf)==2083*589
assert list(buf[159*2083+2025:167*2083+2025:2083])==[255,255,151,13,228,255,255,255]
def read(path):return json.loads(Path(path).read_bytes(),parse_float=F)
sources=read('source/edge.json')
masks=read('source/masks.json')
markers=(1524,1674,1734,1779,1806,1824,1884,1929,1956,1974,2034)
candidates={}
for col in range(1562,2026):
 ceiling=140 if col>1777 else 225
 candidates[col]=[(row,buf[row*2083+col])for row in range(ceiling,483) if buf[row*2083+col]<235]
def check(cut,rad,pixel,src):
 j=0
 for col,rows in candidates.items():
  if any(abs(col-m)<=rad for m in markers):continue
  if col==2025 and pixel is not None:rows=[(r,pixel if r==161 else u)for r,u in rows]
  hits=[(r,255-u)for r,u in rows if u<cut]
  if not 0<len(hits)<=5 or max(w for _,w in hits)<105:continue
  if hits[-1][0]>=482 or hits[-1][0]-hits[0][0]!=len(hits)-1:continue
  ordinate=F(1945,4)-F(sum(r*w for r,w in hits),sum(w for r,w in hits))
  assert src['x'][j]+F(6095,4)==col
  assert abs(ordinate-src['y'][j])<=F(1,200000000),(cut,rad,col,j)
  j+=1
 assert j==len(src['x'])==len(src['y'])
 return j
total=0
for key,v in sources.items():
 cut=int(key.split('_')[0]);pixel={'151_pixel':150,'152_pixel':152}.get(key)
 total+=check(cut,8,pixel,v)
for cut in [150,180,210,235]:
 for rad in (8,10,12):
  total+=check(cut,rad,None,masks[f'ben_C_{cut}_{rad}'])
print('image samples',hashlib.sha256(buf).hexdigest(),'positions incl repeated reads',total)
