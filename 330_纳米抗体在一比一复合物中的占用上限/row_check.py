"""Independent horizontal integration of nanobody curves, separate pixel rules.
Use the two outer strokes per peak and height. Approximate the lowest 4 rows
by the nearest width. This avoids overplotting on the drawn horizontal axis.
"""
from pypdf import PdfReader
import numpy as np
from pathlib import Path
import json

def scan(code,im,cut=80,base=677,skip=4):
    r,g,b=im.transpose(2,0,1)
    if code=='B':
        mask=(r>190)&(g>90)&(r-b>cut)&(r-g>32)&(b<125)
        scale,origin=160,627
        pieces=[(787,890),(890,1033),(1033,1267)]
    else:
        mask=(r>165)&(g<138)&(b>118)&(r-g>cut)&(b-g>35)
        scale,origin=168,1209
        pieces=[(1377,1635),(1635,1881)]
    sums=[]
    for lo,hi in pieces:
        M,S=0.,0.
        for j in range(1,base-30):
            y=base-max(j,skip)
            xx=np.flatnonzero(mask[y,lo:hi+1])+lo
            if not len(xx):continue
            cutpoints=np.nonzero(np.diff(xx)>2)[0]+1
            if not len(cutpoints):continue
            x0=xx[:cutpoints[0]].mean()
            x1=xx[cutpoints[-1]:].mean()
            width=(x1-x0)/scale
            M+=width
            S+=width*((x0+x1)/2-origin)/scale
        sums.append((M,S))
    area=sum(x for x,y in sums)
    return [1-sums[-1][0]/area,sum(y for x,y in sums)/area]

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    image=np.array(PdfReader('inputs/PMC12131814.1.pdf').pages[29].images[0].image.convert('RGB'),dtype=int)
    q=json.loads(Path('results.json').read_bytes())
    rows={}
    for i,k in enumerate(('B','C')):
        l,m=scan(k,image)
        all_tests=np.array([scan(k,image,level,677,z) for level in (60,80,100) for z in (3,4,5)])
        rows[k]=dict(low=l,mean=m,low_range=[float(min(all_tests[:,0])),float(max(all_tests[:,0]))],
                     mean_range=[float(min(all_tests[:,1])),float(max(all_tests[:,1]))])
        print(k,rows[k])
        assert abs(l-q['plots'][i]['central']['low'])<.02
        assert abs(m-q['moments'][i]['n'])<.04
        assert rows[k]['mean_range'][0]>q['moments'][i]['ceilings'][2]
    Path('crosscheck.json').write_bytes((json.dumps(rows,indent=2)+'\n').encode())
