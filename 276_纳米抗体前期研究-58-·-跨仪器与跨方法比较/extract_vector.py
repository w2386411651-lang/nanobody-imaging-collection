"""Reconstruct plot coordinates from the published PDF. Run from the study folder."""
from pathlib import Path
import sys,hashlib,csv,statistics,pdfplumber
path=Path(sys.argv[1]if len(sys.argv)>1 else 'tmp/8519905.pdf')
assert hashlib.sha256(path.read_bytes()).hexdigest()=='c77fb29563a0a10368537b908cf03bb179632d2534a70260907d67c2c91be36a'
pg=pdfplumber.open(path).pages[12]
def cen(c):return (c['x0']+c['x1'])/2,(c['top']+c['bottom'])/2
def axis(cut,n):
    r=[c for c in pg.rects if 200<c['top']<370 and (c['x0']>300)==cut]
    x=sorted(cen(c)[0] for c in r if .6<c['width']<.8 and 1<c['height']<3)
    y=sorted([cen(c)[1] for c in r if .6<c['height']<.8 and 1<c['width']<3],reverse=True)
    assert len(x)==len(y)==n+1
    def fit(t):
        k=(t[-1]-t[0])/(100*n)
        assert max(abs(v-t[0]-i*100*k)for i,v in enumerate(t))<.06
        return t[0],k
    return *fit(x),*fit(y)
a=axis(False,5);b=axis(True,7)
ids=['N%02d'%k for k in range(1,34) if k not in (28,32)]+['P%02d'%k for k in range(1,10)]
out=[]
for j,left,col,ax,cols in [(11,True,1,a,'AU'),(11,True,2,a,'AB'),(13,False,0,b,'CA'),(13,False,2,b,'DB')]:
    x0,k,y0,h=ax
    circles=[c for c in pg.curves if cen(c)[1]<360 and (cen(c)[0]<300)==left and c['non_stroking_color'][col]>.5]
    assert all(abs(q['width']-2.42)<.06 for q in circles)
    assert all(abs(cen(v)[t]-cen(w)[t])<.003 for v,w in zip(circles[::2],circles[1::2])for t in (0,1))
    points=[cen(c)for c in circles[::2]]
    assert points[-1][0]<x0+16 and points[-1][1]<y0-100
    keys=[i for i in ids if i!='N14'and (cols!='AU'or i!='N10')]
    assert len(points)==len(keys)+1
    uv=[]
    for n,(r,(x,y)) in enumerate(zip(keys,points[:-1],strict=True),1):
        u=(x-x0)/k;v=(y-y0)/h
        for axis_name,c,origin,scale,value,unit in [('x',x,x0,k,u,cols[0]),('y',y,y0,h,v,cols[1])]:
            out.append([j,cols,n,r,axis_name,unit,*[f'{i:.9f}'for i in (c,origin,scale,value,.24/abs(scale))]])
        uv.append((u,v))
    print(cols,len(uv),statistics.correlation(*zip(*uv)))
with open('source/vector.csv','w',encoding='utf8',newline='')as f:
    w=csv.writer(f,lineterminator='\n');w.writerow('figure pair order candidate_id axis column position origin points_per_nM value pixel_nM'.split());w.writerows(out)
