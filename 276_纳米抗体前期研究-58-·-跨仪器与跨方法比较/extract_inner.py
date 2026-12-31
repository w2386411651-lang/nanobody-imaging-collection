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
    k=0 if col in 'AC' else 2 if col in 'BD'else 1
    span=np.maximum(0,rgb[:,:,k]-np.max(np.delete(rgb,k,axis=2),axis=2))
    return span/(115 if k==1 else 240)

from bank import read,write
lines=[]
for col in 'ABCD':
 pix=channel(col)
 for s in read('source/raster'):
    if s['column']!=col:continue
    i=s['id'];x,y=map(float,[s['px'],s['py']])
    y=round(y);x=round(x)
    z=np.flatnonzero(pix[y-1:y+2,:].max(axis=0)>.28)
    z=z[(z>(170 if col in 'AB'else 929))&(z<(730 if col in 'AB'else 1489))]
    edges=[]
    for part in np.split(z,np.flatnonzero(np.diff(z)>3)+1):
        if len(part)>0 and min(part)<=x+6 and max(part)>=x-6:
            edges+=[min(part),max(part)]
    u=float(s['pixel_nM']);o=float(s['origin']);v=float(s['value'])
    if not edges:edges=[x]
    # width 9 protects against the marker ring itself and bar endcaps
    l=max(0,min(v,(min(edges)+9-o)*u));h=max(v,(max(edges)-9-o)*u)
    lines.append([i,col,int(min(edges)),int(max(edges)),s['value'],'%.6f'%l,'%.6f'%h])
write('source/inner','id column left right point lo hi',lines)

from scipy.ndimage import label
a,n=label(channel('V')[1450:1505,945:1485]>.25)
dots=[]
for j in range(1,n+1):
    y,x=np.where(a==j)
    if len(x)>20:
        cx=x.mean()+945
        dots.append([round(cx,4),round(y.mean()+1450,4),len(x),round((cx-924.3)/.795,6)])
assert len(dots)==8
write('source/dots','x y pixels value',sorted(dots))
