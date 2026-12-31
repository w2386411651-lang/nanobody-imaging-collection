"""Reread from alternative scans with local 0 and 100 grid calibration."""
import sys,hashlib,csv,io
import numpy as np
from pypdf import PdfReader
from PIL import Image
from readouts import root,figures,rows
files=[('US','86b0780536e972797ff9d9c9da62aca3b89f67c73d37896076eb8a5537294feb',17),
       ('EP','2fb195a6d75f6289b582183b9925c5789e6ace04e71871e969b2c786447322fa',73)]
def read():
 for path,(pub,sha,p) in zip(sys.argv[1:3],files):
  assert hashlib.sha256(open(path,'rb').read()).hexdigest()==sha
  pdf=PdfReader(path)
  for i in [p,p+1]:
   a=np.asarray(pdf.pages[i-1].images[0].image.convert('L').transpose(Image.Transpose.ROTATE_270))<128
   for j in range(6):
    x={73:271,74:267,17:678,18:701}[i]+j*(261 if i>20 else 246)
    y0,u={73:(1162-j*1.3,6.27),74:(1203-j*1.3,6.12),17:(1703-j*1.1,6.47),18:(1696-j*1.5,6.28)}[i]
    z=a[:,x-23:x+226].sum(1)
    zero=max(q for q in range(round(y0)-18,round(y0)+12) if z[q]>15)
    top=round(y0-u*100)-9
    hundred=top+int(np.argmax(z[top:top+19]))
    for label,offset in [('R',81 if i>20 else 77),('H',195 if i>20 else 184)]:
     v=a[:,x+offset-7:x+offset+8].sum(1)
     for grid in range(0,121,20):
      g=round(zero-grid*(zero-hundred)/100)
      v[g-7:g+8]=0
     start=hundred-97
     score=np.convolve(v[start:zero-125],np.ones(12),'valid')
     edge=start+int(np.where(score>=(16 if label=='R' else 9))[0][0])+6
     yield pub,('A' if i==p else 'B'),j+1,label,zero,hundred,edge
if __name__=='__main__':
 assert len(sys.argv)>=3
 out=io.StringIO()
 w=csv.writer(out,lineterminator='\n')
 w.writerow('pub block row end zero hundred edge'.split())
 w.writerows(read())
 path=root/'reread.csv'
 if '--save' in sys.argv:path.write_bytes(out.getvalue().encode())
 assert out.getvalue()==path.read_text('utf8')
 f=figures(25)
 changes=[]
 for r in rows('reread.csv'):
  z,h,e=map(int,[r['zero'],r['hundred'],r['edge']])
  lo,hi=f[r['block']][int(r['row'])][int(r['end']=='R')]
  t=(z-e)/(z-h)
  changes.append(abs(t-(lo+hi)/2))
  if not lo<=t<=hi:print(r,float(lo),float(hi),t)
 print('n, max change',len(changes),float(max(changes)))
