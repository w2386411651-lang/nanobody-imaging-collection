"""Get disjoint witnesses from flat scatterplot pixels. No attempt to impute the hidden population."""
from pathlib import Path
import hashlib,json
import numpy as np
from PIL import Image
L,T,R,B=1016,270,6440,5796
OFFS=(0,6663)
Image.MAX_IMAGE_PIXELS=135000000

def verify_files(d):
    src=json.loads(Path('sources.json').read_bytes())
    for f,(_,expected) in src.items():
        if hashlib.sha256((d/f).read_bytes()).hexdigest()!=expected:
            raise ValueError('unexpected source '+f)

def bounds_at(t,keep):
    z=np.flatnonzero(keep)
    groups=np.split(z,np.flatnonzero(np.diff(z)>1)+1)
    assert len(groups)==11
    return [float(t+(g[0]+g[-1])/2) for g in groups]

def axes(im,off):
    def crop(a,b,c,d):return np.asarray(im.crop((a,b+off,c,d+off)).convert('L'))
    x=bounds_at(991,(crop(991,5830,6470,5867)<180).any(axis=0))
    y=bounds_at(240,(crop(930,240,977,5830)<180).any(axis=1))
    # Labels x = -0.50, 0, 0.50, 1.0, 1.5. y = 1.50, 1, 0.50, 0, -0.50, -1.
    ex=max(abs(a-(2814+2077.5*(i-3)*.25)) for i,a in enumerate(x))
    ey=max(abs(a-(3655.5-2160*(6-i)*.25)) for i,a in enumerate(y))
    assert max(ex,ey)<12
    return dict(x=x,y=y,max_pixel_residual=[ex,ey])

def pixels(im,off):
    rgb=np.asarray(im.crop((L,off+T,R,off+B)))
    # Palette stored as 24-bit integers. No smoothing or interpolation.
    a=rgb[:,:,0].astype('int32')
    for j in (1,2):
        a*=256
        a+=rgb[:,:,j]
    return a

def seeds(a):
    # All non-white, non-black pixels on a 4 px lattice. For the weak bound
    # favor local interiors for precision. The scores have no inferential role.
    view=a[::4,::4]
    v,u=np.nonzero((view!=0)&(view!=0xffffff))
    x,y=u*4,v*4
    assert min(x.min(),y.min(),a.shape[1]-x.max(),a.shape[0]-y.max())>85
    color=a[y,x]
    score=np.zeros(x.shape,dtype=np.int32)
    for d,e in ((40,0),(28,28),(36,16),(16,36),(33,0),(24,24),(20,0),(12,12)):
        for _ in range(4):
            score+=a[y+e,x+d]==color
            d,e=-e,d
    return x,y,color,score

def possible(a,x,y):
    # Any subpixel center has an integer representative <1 px away.
    # Test a subset of offsets at radius <=39. White always rules out a
    # candidate, black (foreground lines) does not. Ignoring other offsets
    # can only enlarge the outer set.
    j,i=np.nonzero(a!=0xffffff)
    inside=(i>=39)&(i<a.shape[1]-39)&(j>=39)&(j<a.shape[0]-39)
    i,j=i[inside],j[inside]
    for u in range(0,39,2):
        v=int((39**2-u*u)**.5)
        for _ in range(4):
            ok=a[j+v,i+u]!=0xffffff
            i,j=i[ok],j[ok]
            u,v=-v,u
    mask=np.zeros(a.shape,dtype=bool)
    mask[j,i]=True
    mnx,mny=x+100,y+100
    mxx,mxy=x-100,y-100
    # For each offset from the candidate pixel, look up feasible centers
    # in the horizontal segment using run endpoints encoded in row scans.
    for z,w,grid,lo,hi in ((x,y,mask,mnx,mxx),(y,x,mask.T,mny,mxy)):
        h=np.arange(grid.shape[1],dtype=np.int16)
        nxt=np.minimum.accumulate(np.where(grid,h, np.int16(30000))[:,::-1],axis=1)[:,::-1]
        prv=np.maximum.accumulate(np.where(grid,h, np.int16(-30000)),axis=1)
        for k in range(-43,44):
            d=int((43**2-k*k)**.5)
            left,right=nxt[w+k,z-d],prv[w+k,z+d]
            ok=left<=right
            np.minimum(lo,left,out=lo,where=ok)
            np.maximum(hi,right,out=hi,where=ok)
        del nxt,prv
    assert (mnx<=mxx).all() and (mny<=mxy).all()
    return mnx-1,mxx+1,mny-1,mxy+1

def packing(x,y,color,score,r,color_ok=False,boxes=None):
    """One witness per mark at most. Return original image coordinates relative to panel."""
    if boxes is None:boxes=(x-r,x+r,y-r,y+r)
    a,b,c,d=boxes
    # Lexicographic order does not use the data values or discordances.
    order=np.lexsort((x,y,-score,b-a+d-c))
    taken=[]
    while order.size:
        k=order[0]
        taken.append([int(x[k]+L),int(y[k]+T),int(color[k]),int(a[k]+L),int(b[k]+L),int(c[k]+T),int(d[k]+T)])
        j=order[1:]
        sep=((x[j]-x[k])**2+(y[j]-y[k])**2>(2*r)**2)
        if color_ok:sep|=(color[j]!=color[k])
        sep|=(a[j]>b[k])|(b[j]<a[k])|(c[j]>d[k])|(d[j]<c[k])
        order=j[sep]
    return sorted(taken)

def extract(path):
    panels={}
    with Image.open(path) as im:
        assert im.size==(9934,13234) and im.mode=='RGB'
        for off in OFFS:
            ax=axes(im,off)
            a=pixels(im,off)
            w=seeds(a)
            tight=possible(a,*w[:2])
            panels[str(off)]={'axis':ax,'seed_count':len(w[0]),'witnesses':{
                'weak':packing(*w,45),'wide':packing(*w,55),
                'color':packing(*w,45,True),'disk':packing(*w,42,True,tight)}}
            del a
    return panels

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    d=Path('inputs')
    verify_files(d)
    res=extract(d/'fricke_s5.tif')
    Path('witnesses.json').write_bytes((json.dumps(res,separators=(',',':'))+'\n').encode())
    for k,v in res.items():print(k,v['axis'],v['seed_count'],{i:len(j) for i,j in v['witnesses'].items()})
