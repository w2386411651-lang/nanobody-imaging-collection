"""Reconstruct plot coordinates from the published PDF. Run from the study folder."""
from pathlib import Path
import sys,hashlib,csv,statistics,pdfplumber
path=Path(sys.argv[1]if len(sys.argv)>1 else '../nanobody_agreement_20261230/tmp/8519905.pdf')
assert hashlib.sha256(path.read_bytes()).hexdigest()=='c77fb29563a0a10368537b908cf03bb179632d2534a70260907d67c2c91be36a'

d=pdfplumber.open(path)
def cen(c):return (c['x0']+c['x1'])/2,(c['top']+c['bottom'])/2
def axes(pg,l,h,n,m,u,v):
 r=[c for c in pg.rects if l<c['top']<h and c['x0']<300]
 x=sorted(cen(c)[0]for c in r if .6<c['width']<.8 and 1<c['height']<3)
 y=sorted([cen(c)[1]for c in r if .6<c['height']<.8 and 1<c['width']<3],reverse=True)
 assert len(x)==n+1 and len(y)==m+1
 def fit(t,step):
    k=(t[-1]-t[0])/((len(t)-1)*step)
    assert max(abs(v-t[0]-i*step*k)for i,v in enumerate(t))<.065
    return t[0],k
 return *fit(x,u),*fit(y,v)
ids=['N%02d'%k for k in range(1,34) if k not in (28,32)]+['P%02d'%k for k in range(1,10)]
out=[]
for pg,j,h,l,n,m,u,v,c,omit in [(d.pages[7],5,340,170,2,3,50,50,2,['N33']),(d.pages[12],12,605,450,4,5,25,100,2,['N14','N30']),(d.pages[12],12,605,450,4,5,25,100,0,['N14'])]:
    x0,k,y0,b=axes(pg,l,h,n,m,u,v)
    circles=[a for a in pg.curves if l<cen(a)[1]<h and cen(a)[0]<300 and a['non_stroking_color'][c]>.5]
    assert all(abs(cen(t)[i]-cen(q)[i])<.003 for t,q in zip(circles[::2],circles[1::2])for i in (0,1))
    pts=[cen(a)for a in circles[::2]]
    assert pts[-1][0]<x0+16 and pts[-1][1]<y0-100
    keys=[i for i in ids if i not in omit]
    assert len(pts)==len(keys)+1
    for pos,(i,(x,y))in enumerate(zip(keys,pts[:-1],strict=True),1):
        out.append([j,'B'if c==2 else 'A',pos,i,*[f'{z:.10f}'for z in (x,y,x0,y0,k,b,(x-x0)/k,(y-y0)/b,.24/k,-.24/b)]])
with open('source/coords.csv','w',encoding='utf8',newline='')as f:
    w=csv.writer(f,lineterminator='\n');w.writerow('fig col order candidate_id x y x0 y0 stepx stepy xval yval ex ey'.split());w.writerows(out)
print('Read',len(out),'central pairs')
