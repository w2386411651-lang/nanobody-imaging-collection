"""Cross-check from raw PDF operators with pypdf instead of pdfplumber.
Pass the unchanged public PDF as the first argument. No network access."""
import sys,hashlib,logging
from pathlib import Path
from fractions import Fraction as F
from contrast import d,lam,horizontal,W,contrast
from pypdf import PdfReader
logging.disable(logging.WARNING)
pdf=Path(sys.argv[1])
assert hashlib.sha256(pdf.read_bytes()).hexdigest()=='05cd8c6ec394f6a3a5da5c2d8eba9ad3a44d8911ca8e7a2c3a4a2ac7794c7e2a'
page=PdfReader(str(pdf)).pages[3];o=page.get_contents().operations
assert int(page.mediabox.height)==792
assert not any(k==b'cm' for v,k in o[:3377])
def num(v):return F(str(v))
def pair(v):return (num(v[-2]),792-num(v[-1]))
segs={'N':[],'D':[],'R':[]}
assert o[305][1]==b'w' and num(o[305][0][0])==W
for v,k in o[303:3376]:
    if k==b'SCN':color={(0,.2,0):'N',(1,0,0):'R',(0,0,1):'D'}[tuple(map(float,v))]
    if k==b'm':last=pair(v)
    if k in (b'l',b'c'):
        curr=pair(v)
        if k==b'c':
            # Check the full Bezier convex hull lies outside the four test cuts.
            xs=[last[0]]+[num(x) for x in v[::2]]
            for t in lam:
                lo,hi=horizontal(t)
                assert max(xs)<lo-W/2 or min(xs)>hi+W/2
        else:segs[color].append([last,curr])
        last=curr
for key,s in segs.items():
    assert contrast(s)==contrast(d['cd'][key]),key
rects=[]
for v,k in o[6656:]:
    if k==b're' and 20<abs(float(v[2]))<21:
        h=abs(num(v[3]))
        if not rects or h!=rects[-1]:rects.append(h)
assert len(rects)==4
assert rects==[a-b for a,b,*_ in d['bars']]
print('PASS raw PDF operators, four bar heights and all 12 exact wavelength intervals')
