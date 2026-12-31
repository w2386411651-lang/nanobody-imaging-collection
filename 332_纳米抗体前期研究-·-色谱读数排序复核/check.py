"""Read-only certificate checker. Does not import the extraction or matching code."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
import json,sys,hashlib,math

if not __debug__:raise SystemExit('Run without -O')
def load(n):return json.loads(Path(n).read_bytes())
w,q=load('witnesses.json'),load('results.json')
def rect(w,p,e):
    _,_,_,l,r,t,b=w
    return (F(200*(l-p-2814)-4156*e,4155),F(200*(r+p-2814)+4156*e,4155),
            F(100*(7311-2*(b+p)),4320)-e,F(100*(7311-2*(t-p)),4320)+e)

def expand(s,d):
    return [(x-d,X+d,y-d,Y+d) for x,X,y,Y in s]

def conflict(a,b):
    return a[1]<b[0] and a[2]>b[3]

def disjoint(chains):
    bag=[v for c in chains for v in c]
    assert len(bag)==len(set(bag))

def fit(s,keep):
    # Actually construct a strictly increasing polygonal path through the retained rectangles.
    # Work in exact rational coordinates. Equality of endpoints is handled by stress-test slack.
    assert len(keep)==len(set(keep))
    ids=set(keep)
    pts=[]
    x=y=F(-10000)
    while ids:
        left=min(s[i][1] for i in ids)
        low=min(s[i][3] for i in ids)
        choices=[i for i in ids if s[i][0]<left and s[i][2]<low]
        assert choices,('contact',left,low)
        i=min(choices)
        a,b,c,d=s[i]
        x1=max(a,x+F(1,10**12))
        y1=max(c,y+F(1,10**12))
        assert a<=x1<=b and c<=y1<=d and x1>x and y1>y
        pts.append([i,x1,y1])
        x,y=x1,y1
        ids.remove(i)
    return pts

def validate(s,z):
    n=len(s)
    assert z['n']==n
    chains=z['chains']
    disjoint(chains)
    for row in chains:
        assert len(row)>1 and all(0<=i<n for i in row)
        for i,j in combinations(row,2):assert conflict(s[i],s[j])
    assert z['omit']==sum(len(c)-1 for c in chains)==n-len(z['antichain'])
    assert all(0<=i<n for i in z['antichain'])
    assert z['rev_pairs']==sum(conflict(a,b) or conflict(b,a) for a,b in combinations(s,2))
    assert z['up_down']==[i for i,(l,r,b,t) in enumerate(s) if l>0>t]
    assert z['down_up']==[i for i,(l,r,b,t) in enumerate(s) if b>0>r]
    disjoint(z['sign_pairs'])
    for i,j in z['sign_pairs']:
        assert 0<=i<n and 0<=j<n and s[i][1]<s[j][0] and s[i][2]>0>s[j][3]
    # Predict upward if x>=cutoff. Threshold sweep gives exact optimistic error among known signs.
    eps=F(1,10**7)
    wider=expand(s,eps)
    cuts=sorted({v for a in wider for v in a[:2]})
    cuts.extend([max(cuts)+1,min(cuts)-1])
    low=min(sum((b>0 and r<cut) or (t<0 and l>=cut) for l,r,b,t in wider) for cut in cuts)
    assert low==len(z['sign_pairs'])==z['errors']
    try:return fit(s,z['antichain'])
    except AssertionError as err:
        assert err.args[0][0]=='contact'
        print('Edge contact. Constructing path with +1e-7 pp slack.')
        return fit(wider,z['antichain'])

def study():
    paths={}
    for k,u in w.items():
        ax=u['axis']
        assert len(ax['x'])==len(ax['y'])==11
        assert max(abs(v-2814-(i-3)*2077.5/4) for i,v in enumerate(ax['x']))<12
        assert max(abs(v-3655.5-(i-6)*540) for i,v in enumerate(ax['y']))<12
        for name,(m,p,e) in q['cases'].items():
            s=[rect(f,p,e) for f in u['witnesses'][m]]
            paths[k,name]=validate(s,q['panels'][k][name])
        s=[rect(f,12,0) for f in u['witnesses']['weak']]
        fit(s,q['panels'][k]['base']['antichain'])
        validate([(a,b,-d,-c) for a,b,c,d in s],q['decreasing'][k])
        for j,v in q['stress'][k].items():
            d=F(*v['fraction_pp'])
            assert d>0
            rows=v['chains']
            disjoint(rows)
            assert sum(len(c)-1 for c in rows)>int(j)
            for chain in rows:
                for i,h in combinations(chain,2):
                    assert 0<=i<len(s) and 0<=h<len(s)
                    assert s[h][0]-s[i][1]>=2*d and s[i][2]-s[h][3]>=2*d
            assert len(s)-len(v['keep'])<=int(j)
            assert all(0<=i<len(s) for i in v['keep'])
            path=fit(expand(s,d+F(1,10**7)),v['keep'])
            u=expand(s,d)
            # At exactly d, prefix maxima of lower endpoints stay within every box.
            # Add increments strictly smaller than any positive extra slack / n.
            assert all(u[i][0]<=u[h][1] and u[i][2]<=u[h][3]
                       for (i,x,y),(h,X,Y) in combinations(path,2))
    print('PASS chains, disjointness, pairs, exact rational fits, threshold sweeps, stress')
    return paths

def raw():
    from PIL import Image
    import numpy as np
    Image.MAX_IMAGE_PIXELS=135000000
    for f,(_,expected) in load('sources.json').items():
        assert hashlib.sha256((Path('inputs')/f).read_bytes()).hexdigest()==expected
    masks=[]
    with Image.open('inputs/fricke_s5.tif') as im:
        # Match the entire frame interior, even a little outside the crop used in extraction.
        for off,u in w.items():
            h=int(off)
            img=np.asarray(im.crop((1009,h+264,6448,h+5805)))
            mask=(img!=0).any(axis=2)&(img!=255).any(axis=2)
            yy,xx=np.where(mask)
            assert xx.min()+1009>=1016 and yy.min()+264>=270 and xx.max()+1009<6440 and yy.max()+264<5796
            masks.append(mask)
            print('panel',h,'nonblack ink',len(xx))
            for name,obs in u['witnesses'].items():
                r={'weak':45,'wide':55,'color':45,'disk':42}[name]
                for x,y,color,l,g,t,b in obs:
                    assert 1016<=x<6440 and 270<=y<5796
                    assert 0<color<0xffffff and color==int.from_bytes(bytes(im.getpixel((x,y+h))),'big')
                    if name!='disk':
                        assert [l,g,t,b]==[x-r,x+r,y-r,y+r]
                        continue
                    # Exhaustive local grid rather than row scans. Generate 39 px probes independently.
                    pts=np.arange(-43,44)
                    i,j=np.nonzero(pts[:,None]**2+pts[None,:]**2<=43**2)
                    X,Y=pts[j]+x,pts[i]+y
                    window=img[y-264-84:y-264+85,x-1009-84:x-1009+85]
                    ink=(window!=255).any(axis=2)
                    px,py=X-x+84,Y-y+84
                    ok=ink[py,px]
                    for d in range(0,39,2):
                        e=math.isqrt(39**2-d*d)
                        for dx,dy in [(d,e),(-d,-e),(e,-d),(-e,d)]:
                            ok=ok&ink[py+dy,px+dx]
                    assert ok.any()
                    assert [l,g,t,b]==[min(X[ok])-1,max(X[ok])+1,min(Y[ok])-1,max(Y[ok])+1]
                for a,b in combinations(obs,2):
                    diff=math.dist(a[:2],b[:2])>2*r
                    if name in ('color','disk'):diff|=a[2]!=b[2]
                    if name=='disk':
                        diff|=a[4]<b[3] or b[4]<a[3] or a[6]<b[5] or b[6]<a[5]
                    assert diff
    x,y=masks
    print('PASS raw pixels, disjoint witnesses and 39/43 disks. IoU %.6f'%((x&y).sum()/(x|y).sum()))

if __name__=='__main__':
    study()
    if '--raw' in sys.argv:raw()
