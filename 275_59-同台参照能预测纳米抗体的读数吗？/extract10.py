"""Reconstruct plot coordinates from the published PDF. Run from the study folder."""
from pathlib import Path
import sys,hashlib,csv,statistics,pypdf,numpy as np
path=Path(sys.argv[1]if len(sys.argv)>1 else 'tmp/8519905.pdf')
assert hashlib.sha256(path.read_bytes()).hexdigest()=='c77fb29563a0a10368537b908cf03bb179632d2534a70260907d67c2c91be36a'

from scipy.signal import correlate2d
from PIL import Image
import io
im=pypdf.PdfReader(path).pages[11].images[0]
rgb=np.asarray(Image.open(io.BytesIO(im.data)).convert('RGB'),float)
assert rgb.shape==(2100,1500,3)
ids=['N%02d'%k for k in range(1,34) if k not in (28,32)]+['P%02d'%k for k in range(1,10)]
out=[]

# Digital marker detection using a ring template, estimated radius 6 px.
def channel(col):
    k='AC'.find(col)
    k=0 if col in 'AC' else 2 if col in 'BD'else 1
    span=np.maximum(0,rgb[:,:,k]-np.max(np.delete(rgb,k,axis=2),axis=2))
    return span/(115 if k==1 else 240)
for col,j,x0,x1 in [('A',0,205.5,656.2),('B',0,205.5,656.2),('C',1,964.65,1414.65),('D',1,964.65,1414.65),('U',0,205.5,656.2),('V',1,964.65,1414.65)]:
    pix=channel(col)
    off=5.15 if col in 'AC' else -5.15 if col in 'UV' else 0
    for i,r in enumerate(ids):
        if col=='A' and r=='N14' or col=='U' and r in ('N10','N14') or col=='V'and r not in 'N02 N06 N10 N13 N14 N17 N20 P05'.split():continue
        y0=(104.45 if j else 110.45)+25.47*i+off
        m=round(y0)
        l=int(x0)-14;h=int(x0)+300
        strip=pix[m-10:m+11,l:h]
        y,x=np.mgrid[-8:9,-8:9]
        # Ignore the central horizontal stripe of the error bars.
        rho=np.sqrt(y**2+x**2)
        mask=(np.exp(-((rho-5.87)**2)/1.75)-.37*np.exp(-((rho-3.3)**2)/2.0))*(abs(y)>1)
        scores=correlate2d(strip,mask,mode='valid')
        ii,jj=np.unravel_index(np.argmax(scores),scores.shape)
        assert 0<jj<scores.shape[1]-1
        a,b,c=scores[ii,jj-1:jj+2]
        px=l+jj+8+0.5*(a-c)/(a+c-2*b)
        val=(px-x0)*1200/(x1-x0)
        out.append([r,col,*[f'{v:.6f}'for v in (px,m+ii-2,x0,x1,val,1200/(x1-x0),b)]])
with open('source/raster.csv','w',encoding='utf8',newline='')as f:
    w=csv.writer(f,lineterminator='\n');w.writerow('id column px py origin end1200 value pixel_nM ring_score'.split());w.writerows(out)
print(len(out),'centers')
