"""Figure S3 bar-count input for offline anonymous analysis."""
from pathlib import Path
from collections import Counter
import hashlib
ROOT=Path(__file__).resolve().parent
DIGEST="514bf4088ba7cc8c32fb52753e0f3a1dd3d5951c9e977bd177e3401204ed64c6"
URL="https://static-content.springer.com/esm/art:10.1007%2Fs00259-025-07115-3/MediaObjects/259_2025_7115_MOESM1_ESM.pdf"
P=(2,13,12)
N=(4,6,4)
ALL=(9,22,19)
MIS=tuple(t-r-s for t,r,s in zip(ALL,P,N))
# Histogram of top edges. Blue = MPR, orange = non-MPR.
BLUE={128:1,180:1,272:1,292:1,324:1,335:1,345:2,356:3,376:3,386:3,406:2,
      427:1,448:2,459:2,479:2,489:1}
ORANGE={386:2,406:1,438:1,458:1,479:1,489:1,500:3,520:1,530:1,541:1,550:1}

def require(ok,why):
    if not ok:raise ValueError(why)

def levels(move=None):
    """Low to high (MPR, non-MPR). None rounds to tenths, signed shifts move
    the original edges equally and oppositely. Positive favours MPR."""
    counts={}
    for j,bar in enumerate((BLUE,ORANGE)):
        for y,k in bar.items():
            v=round((735-y)*70/721) if move is None else 735-y+move*(1-2*j)
            counts.setdefault(v,[0,0])[j]+=k
    return tuple(tuple(counts[v]) for v in sorted(counts))

def check(path):
    import numpy as np
    from pypdf import PdfReader
    path=Path(path)
    require(hashlib.sha256(path.read_bytes()).hexdigest()==DIGEST,'Different PDF version')
    pdf=PdfReader(path)
    require(len(pdf.pages)==5,'Page count')
    groups=[' '.join(part.split()) for part in pdf.pages[0].extract_text().split('Supplementary Table ')]
    require('Negative Low-positive High-positive' in groups[1],'PD-L1 levels')
    for row in ['Non-MPR 4 6 4 14','MPR 2 13 12 27','Total 6 19 16 41',
                'Non-response 5 6 3 14','Response 4 16 16 36','Total 9 22 19 50']:
        require(row in groups[1],row)
    require('10 0 10 Response 4 27 31' in groups[3],'FDG follow-up')
    require('Waterfall chart of baseline' in pdf.pages[3].extract_text(),'Fig. S3')
    a=np.array(pdf.pages[3].images[0].image.convert('RGB')).astype(int)
    require(a.shape==(781,1325,3),'Native dimensions')
    r,g,b=a.transpose((2,0,1))
    mask=(abs(r-b)>110)&(g<165)
    for y in (665,690,705):
        c=np.flatnonzero(mask[y])
        cols=np.split(c,np.where(np.diff(c)>1)[0]+1)
        require(len(cols)==41 and all(6<=len(cs)<=12 for cs in cols),'Bars')
        raw=[Counter(),Counter()]
        for cs in cols:
            x=int(np.median(cs))
            top=int(np.flatnonzero(mask[95:712,x])[0])+95
            raw[int(r[y,x]>b[y,x])][top]+=1
        require(raw==[BLUE,ORANGE],'Bar histogram')
    return True

if __name__=='__main__':
    import sys
    check(sys.argv[1] if len(sys.argv)>1 else ROOT/'inputs'/'Zhou2025.pdf')
    print('PASS: supplement identity, rows, bar colours and heights at three cuts.')
