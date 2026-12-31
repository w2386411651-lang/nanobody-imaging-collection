"""Reconstruct plot coordinates from the published PDF. Run from the study folder."""
from pathlib import Path
import sys,hashlib,csv,statistics,pypdf,numpy as np
path=Path(sys.argv[1]if len(sys.argv)>1 else '../nanobody_agreement_20261230/tmp/8519905.pdf')
assert hashlib.sha256(path.read_bytes()).hexdigest()=='c77fb29563a0a10368537b908cf03bb179632d2534a70260907d67c2c91be36a'

from scipy.signal import correlate2d
from PIL import Image
import io
im=pypdf.PdfReader(path).pages[6].images[0]
rgb=np.asarray(Image.open(io.BytesIO(im.data)).convert('RGB'),float)
assert rgb.shape==(2202,826,3)
ids=['N%02d'%k for k in range(1,34) if k not in (28,32)]+['P%02d'%k for k in range(1,10)]
out=[]

# Digital marker detection using a ring template, estimated radius 6 px.
def channel(col):
    k=0 if col in 'AC' else 2 if col in 'BD'else 1
    span=np.maximum(0,rgb[:,:,k]-np.max(np.delete(rgb,k,axis=2),axis=2))
    return span/(115 if k==1 else 240)
for col in 'AB':
    pix=channel(col)
    for i,r in enumerate(ids):
        m=round(116.0+28.836*i+(6 if col=='A'else 0))
        y,x=np.mgrid[-9:10,-9:10]
        rho=np.sqrt(y**2+x**2)
        mask=(np.exp(-((rho-6.7)**2)/1.85)-.37*np.exp(-((rho-3.4)**2)/2.0))*(abs(y)>1)
        strip=pix[m-12:m+13,170:588]
        if col=='B':
            # Whole column manually inspected on the labelled 826px-wide original.
            # Rounded integer centre positions. Several partial markers and endcaps defeat the detector.
            px=[334,481,430,382,366,442,346,378,306,374,394,410,362,374,318,354,362,366,362,402,370,426,362,378,398,366,354,406,398,226,366,422,410,498,406,394,426,322,410,362][i]
            ii=3
            b=''
        else:
            scores=correlate2d(strip,mask,mode='valid')
            ii,jj=np.unravel_index(np.argmax(scores),scores.shape)
            a,b,c=scores[ii,jj-1:jj+2]
            px=170+jj+9+0.5*(a-c)/(a+c-2*b)
        val=(px-162.4)*160/(800.55-162.4)
        out.append([r,col,*[f'{v:.8f}'for v in (px,m+ii-3,val,160/638.15)],b if b==''else f'{b:.8f}'])
with open('source/fig4.csv','w',encoding='utf8',newline='')as f:
    w=csv.writer(f,lineterminator='\n');w.writerow('id col px py x_um pixel_um strength'.split());w.writerows(out)
print('Read',len(out),'labelled centers')
