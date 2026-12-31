"""Visible chart coordinates only. Optional re-read using Pillow, numpy and pypdf."""
from pathlib import Path
import csv,io,hashlib,sys
from pypdf import PdfReader
from PIL import Image
import numpy as np
root=Path(__file__).resolve().parent
src=Path(sys.argv[1])
assert hashlib.sha256(src.read_bytes()).hexdigest()=='86b0780536e972797ff9d9c9da62aca3b89f67c73d37896076eb8a5537294feb'
pdf=PdfReader(src)
def first(v,tests,y):
    z=[]
    for length,thr in tests:
        b=np.convolve(v,np.ones(length),'valid')
        assert b.max()>thr
        z.append(int(np.argmax(b>thr)+y+length//2))
    return z
def panels():
 for i,block in [(17,'A'),(18,'B'),(29,'C')]:
    im=pdf.pages[i-1].images[0].image.convert('L').transpose(Image.Transpose.ROTATE_270)
    assert im.size==(3300,2560)
    a=np.asarray(im)<128
    for k in range(6):
        if i<20:
            x=(678 if i==17 else 701)+246*k
            zero=round((1703-1.1*k) if i==17 else (1696-1.5*k))
            unit=6.47 if i==17 else 6.28
            line=a[:,x-4:x+212].copy()
            for q in range(0,121,20):line[round(zero-q*unit)-6:round(zero-q*unit)+7]=0
            for j in (2,5):
                left=round(j*31.1)+4+(4 if j==2 else 24)
                right=left+(22 if j==2 else 20)
                hits=first(line[850:1550,left:right].sum(1),[(6,5),(13,14),(18,30 if j==2 else 17),(25,78 if j==2 else 28)],850)
                yield i,block,k+1,'R' if j==2 else 'H',x-4+left,x-5+right,zero,unit,*hits
        else:
            x=[649,961,1273,1585,1897,2209][k]
            zero=round(1596-k*1.3);unit=6.31
            for j in [0,1]:
                b=x+62*j
                v=a[880:1110,b+10:b+58].sum(1)
                hits=first(v,[(10,t)for t in (46,50,54,58)],880)
                yield i,block,k+1,'R' if j==0 else 'H',b+10,b+57,zero,unit,*hits
s=io.StringIO()
w=csv.writer(s,lineterminator='\n')
w.writerow('page block row end left right zero px_per_unit mark1 mark2 mark3 mark4'.split())
w.writerows(panels())
target=root/'bars.csv'
if '--save' in sys.argv:target.write_bytes(s.getvalue().encode())
assert target.read_text('utf8')==s.getvalue()
print('PASS 36 bars')
