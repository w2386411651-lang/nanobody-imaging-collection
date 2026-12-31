"""Independent offline audit. Inputs: published raster ROC panel only.
Coordinates in native pixels. No patient-level data exported."""
from pathlib import Path
from hashlib import sha256
from collections import Counter
from functools import lru_cache
from itertools import product
import sys
import numpy as np
from pypdf import PdfReader
from PIL import Image, ImageFilter
P=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'inputs'/'Zhou2025.pdf'
assert sha256(P.read_bytes()).hexdigest()=='514bf4088ba7cc8c32fb52753e0f3a1dd3d5951c9e977bd177e3401204ed64c6'
f=PdfReader(P)
rgb=np.array(f.pages[2].images[0].image.convert('RGB')).astype(int)
r,g,b=rgb.transpose(2,0,1)
assert rgb.shape==(647,1466,3)
x0,x1,y0,y1=200.,642.,499.,57.
def coords(i,j):
 return x0+i*(x1-x0)/14,y0-j*(y0-y1)/27
def blue_pixels(th):
 blue=(b-g>=35*th)&(g-r>=20*th)&(b-r>=65*th)
 blue[:,:195]=blue[:,650:]=0
 y,x=np.where(blue)
 return x,y
def dist(x,y,X,Y,A,B):
 dx=A-X
 dy=B-Y
 t=np.clip(((x-X)*dx+(y-Y)*dy)/(dx*dx+dy*dy),0,1)
 return (x-X-t*dx)**2+(y-Y-t*dy)**2

def enumerate_paths(th=1,rad=4,inkradius=3,white=220):
 x,y=blue_pixels(th)
 mask=rgb.min(axis=2)<white
 if inkradius is not None:
    near=np.array(Image.fromarray(mask.astype(np.uint8)).filter(ImageFilter.MaxFilter(2*inkradius+1)))
 z=x-y
 # Any blue pixel with x-y in the arc span must be <=sqrt(2)*r
 # away from that arc if the path comes within Euclidean r. If
 # the closest point falls outside the arc, the arc endpoint is
 # between that projection and the pixel projection. Each coordinate
 # of pixel minus endpoint then has absolute value <=r by monotonicity.
 @lru_cache(None)
 def arcs(i,j):
    X,Y=coords(i,j)
    out=[]
    for a,b in product(range(i,15),range(j,28)):
        if a==i and b==j:continue
        A,B=coords(a,b)
        if inkradius is not None:
           if not near[round(B),round(A)]:continue
           t=np.linspace(0,1,int(np.ceil(max(A-X,Y-B)))+1)
           if not near[np.rint(Y+t*(B-Y)).astype(int),np.rint(X+t*(A-X)).astype(int)].all():continue
        ids=np.where((z>=X-Y)&(z<=A-B))[0]
        if ids.size and not (dist(x[ids],y[ids],X,Y,A,B)<=2*rad**2).all():continue
        cover=dist(x,y,X,Y,A,B)<=rad**2
        out.append((a,b,cover))
    return out
 def dfs(i,j,path,rem):
    if (i,j)==(14,27):
      if not rem.any():yield tuple(path)
      return
    for a,b,c in arcs(i,j):
        if path:
            u,v=path[-1]
            if (i==a==u or j==b==v):continue
        X,Y=coords(a,b)
        left=rem&~c
        if (((x<X-rad)|(y>Y+rad))&left).any():continue
        yield from dfs(a,b,path+[(i,j)],left)
 yield from dfs(0,0,[],np.ones(len(x),dtype=bool))

def u2(path):return sum((k-i)*(j+l)for (i,j),(k,l) in zip(path,path[1:]+((14,27),)))
@lru_cache(None)
def apn_path():
 img=np.array(f.pages[3].images[0].image.convert('RGB')).astype(int)
 R,G,B=img.transpose(2,0,1)
 m=(np.abs(R-B)>75)&(G<170)
 mask=m[700,:]
 inds=np.where(mask)[0]
 areas=np.split(inds,np.where(np.diff(inds)>1)[0]+1)
 bars=[(np.where(m[100:730,c].mean(axis=1)>.5)[0][0],int(B[700,c].mean()>R[700,c].mean())) for c in areas if len(c)>4]
 assert len(bars)==41 and sum(j for y,j in bars)==27
 ranks=Counter((round((735-y-100)/10.3),j) for y,j in bars)
 i=j=0
 path=[]
 for s in sorted(set(u for u,v in ranks),reverse=True):
    path.append((i,j))
    i+=ranks[s,0];j+=ranks[s,1]
 return tuple(path)
def placements(path):
 cases=[];ctrl=[]
 for (x,y),(a,b) in zip(path,path[1:]+((14,27),)):
    cases.extend([(28-a-x)/28]*(b-y))
    ctrl.extend([(b+y)/54]*(a-x))
 assert len(cases)==27 and len(ctrl)==14
 assert abs(np.mean(cases)-u2(path)/756)<1e-8 and abs(np.mean(ctrl)-u2(path)/756)<1e-8
 return np.sort(cases),np.sort(ctrl)
import math
def stat(placements):
 m,n=placements
 se=math.sqrt(np.var(m,ddof=1)/27+np.var(n,ddof=1)/14)
 eff=np.mean(m)
 return tuple(float(x) for x in (eff,eff-1.96*se,eff+1.96*se,se,math.erfc(abs(eff)/(se*math.sqrt(2)))))
def paired(a,b,sign=1):
 return stat(tuple(x-y[::sign] for x,y in zip(placements(a),placements(b))))
def rank_p(path):
 return math.erfc(abs(u2(path)/2-189)/math.sqrt(2*27*14*42/12))

def verify(a,z):
    def rounded(p):return [round(q,2) for q in stat(placements(p))[:3]]
    print('Doubled U',u2(z),'marginal DeLong 95% CI',stat(placements(z))[:3],'untied null normal rank p',rank_p(z))
    for sign in (1,-1):
        print('within-class matching order',sign,'delta/CI/SE/normal two-sided p',paired(a,z,sign))
    assert paired(a,z,1)[-1]<.05<paired(a,z,-1)[-1]
    return rounded(z)

def run():
    # Figure 3 bars read to approximate nearest tenth, not unrounded SUV.
    a=apn_path()
    assert u2(a)==665
    assert [round(q,2) for q in stat(placements(a))[:3]]==[.88,.77,.99]
    print('Waterfall marginal AUC and interval',stat(placements(a))[:3])
    # All horizontal and vertical repeats contracted. Collinear diagonals
    # retained as separate tie patterns. Curve may be hidden by ANY ink.
    for th,rad,w in [(1,4,3),(1,6,5),(1,8,8),(1.5,6,5),(1,4,None)]:
        paths=list(enumerate_paths(th,rad,w))
        hist=Counter(map(u2,paths))
        print('blue multiplier, pixel radius, ink radius, paths, min-max 2U',th,rad,w,len(paths),min(hist),max(hist))
        if w==3:
            assert hist==Counter({507:1,506:1,503:1})
            assert verify(a,max(paths,key=u2))==[.67,.49,.85]
        if w is not None:
            assert max(hist)<.675*756
        else:
            # Not compatible with the no-white-gap requirement. This is
            # a separate abstract-and-blue-only sensitivity, not a claim
            # that the published ROC and abstract are jointly reproduced.
            paths=[p for p in paths if [round(q,2) for q in stat(placements(p))[:3]]==[.68,.50,.86]]
            print('Dropping ink support, ALSO matching printed AUC/CI',len(paths),Counter(map(u2,paths)))
            assert len(paths)==109
            assert verify(a,next(p for p in paths if u2(p)==514))==[.68,.5,.86]
        aligned=[paired(a,z,1)[-1] for z in paths]
        opposite=[paired(a,z,-1)[-1] for z in paths]
        assert max(aligned)<.05<min(opposite)
        print('P-value ranges across permitted FDG curves: aligned',min(aligned),max(aligned),'opposite',min(opposite),max(opposite))
    print('PASS. No assertion of actual paired outcomes or publisher error.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    run()
