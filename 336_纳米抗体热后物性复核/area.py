"""Recover changes in the SEC denominator, assuming a common area definition."""
from PIL import Image
import numpy as np
from math import hypot

def runs(indices):
    return [(int(c[0]),int(c[-1])) for c in np.split(indices,np.flatnonzero(np.diff(indices)>1)+1) if c.size]

def fit(xs,ys):
    a,b=np.polyfit(xs,ys,1)
    return (float(a),float(b),float(max(abs(a*np.array(xs)+b-ys))))

def components(mask):
    # 8-connected horizontal runs. Retain the box and pixel count only.
    prev=[]
    stats=[]
    parent=[]
    def head(k):
        while parent[k]!=k:
            parent[k]=parent[parent[k]]
            k=parent[k]
        return k
    for y,row in enumerate(mask):
        now=[]
        for l,r in runs(np.flatnonzero(row)):
            n=len(stats)
            stats.append((l,r,y))
            parent.append(n)
            for ll,rr,j in prev:
                if ll>r+1:break
                if rr>=l-1:
                    a,b=head(n),head(j)
                    if a!=b:parent[max(a,b)]=min(a,b)
            now.append((l,r,n))
        prev=now
    boxes={}
    for i,(l,r,y) in enumerate(stats):
        z=boxes.setdefault(head(i),[l,r,y,y,0])
        z[0]=min(z[0],l)
        z[1]=max(z[1],r)
        z[3]=y
        z[4]+=r-l+1
    return list(boxes.values())

def dots(im,offset):
    def cut(l,t,r,b):
        return np.asarray(im.crop((l,t+offset,r,b+offset)).convert('L'))
    xt=runs(np.flatnonzero(cut(991,5830,6470,5867).min(axis=0)<180)+991)
    yt=runs(np.flatnonzero(cut(930,240,977,5830).min(axis=1)<180)+240)
    assert len(xt)==len(yt)==11
    hx=fit([-.5,0,.5,1,1.5],[(a+b)/2 for a,b in xt[1::2]])
    hy=fit([1.5,1,.5,0,-.5,-1],[(a+b)/2 for a,b in yt[::2]])
    assert max(hx[2],hy[2])<6
    # Gray level includes both gray and colored markers. Remove lines and
    # merged groups by shape, then require agreement of the two panels.
    a=cut(1016,270,6440,5796)
    ans=[]
    for l,r,t,b,n in components(a<240):
        w,h=r-l+1,b-t+1
        if 72<=w<=88 and 72<=h<=88 and abs(w-h)<=4 and .70<=n/(w*h)<=.85:
            ans.append(((l+r)/2+1016,(t+b)/2+270))
    return sorted(ans),hx,hy

def limits(x,y,dx,dy):
    assert x-dx>-1 and y-dy>-1
    return ((1+y-dy)/(1+x+dx),(1+y+dy)/(1+x-dx))

def scaling(bands):
    # If t_i = c * e_i and 1/q <= e_i <= q, the possible common
    # multipliers c form [lower_i/q, upper_i*q]. Maximum depth is
    # achieved at the left end of at least one interval.
    a=max(low for low,high in bands)
    b=min(high for low,high in bands)
    lower=max(1,a/b)
    reject={}
    for q in (1,1.1,1.25,1.5,2):
        iv=[(l/q,h*q) for l,h in bands]
        depth=max(sum(l<=x<=h for l,h in iv) for x,_ in iv)
        reject[str(q)]=len(iv)-depth
    return {'max_lower':a,'min_upper':b,'spread_floor':lower,'q_min':lower**.5,'outside':reject}

def trimmed(bands,k):
    # Split k allowed omissions between the intervals ending too far
    # below a target span and those starting too far above it.
    left=sorted((l for l,h in bands),reverse=True)
    right=sorted(h for l,h in bands)
    return max(1,min(left[k-j]/right[j] for j in range(k+1)))

def analyze(path,overlay=None):
    Image.MAX_IMAGE_PIXELS=135000000
    with Image.open(path) as im:
        assert im.size==(9934,13234) and im.mode=='RGB'
        top,ax,ay=dots(im,0)
        bottom,bx,by=dots(im,6663)
        paired=[]
        for x,y in top:
            match=[(u,v) for u,v in bottom if hypot(u-x,v-y)<=2]
            if len(match)==1:paired.append((x,y))
        if overlay:
            from PIL import ImageDraw
            view=im.crop((0,0,6600,6000)).resize((990,900))
            draw=ImageDraw.Draw(view)
            for x,y in paired:
                x*=.15
                y*=.15
                draw.rectangle((x-10,y-10,x+10,y+10),outline='red',width=1)
            view.save(overlay)
    pts=[((x-ax[1])/ax[0],(y-ay[1])/ay[0]) for x,y in paired]
    # Largest rise in share and falling absolute main area.
    ext=max((x,y) for x,y in pts if x>0 and y<0)
    ret={'top':len(top),'bottom':len(bottom),'matched':len(pts),'xticks':ax,'yticks':ay,
         'xticks2':bx,'yticks2':by,'extreme':{'x':ext[0],'y':ext[1],'ratio':(1+ext[1])/(1+ext[0])}}
    for pad in (8,10,12,55):
        dx,dy=pad/ax[0],pad/(-ay[0])
        bands=[limits(x,y,dx,dy) for x,y in pts]
        d={'lost':sum(b<1 for a,b in bands),'gain':sum(a>1 for a,b in bands),
           'below_half':sum(b<.5 for a,b in bands),
           'unknown':sum(a<=1<=b for a,b in bands),
           'share_up_area_down':sum(x>dx and y<-dy for x,y in pts),
           'share_down_area_up':sum(x<-dx and y>dy for x,y in pts),
           'both_up_total_down':sum(x>dx and y>dy and b<1 for (x,y),(a,b) in zip(pts,bands)),
           'both_up_total_up':sum(x>dx and y>dy and a>1 for (x,y),(a,b) in zip(pts,bands)),
           'opposite_ratio_bounds':sorted(limits(x,y,dx,dy) for x,y in pts if x>dx and y<-dy),
           'extreme_ratio':limits(*ext,dx,dy),'extreme_x':[ext[0]-dx,ext[0]+dx],
           'extreme_y':[ext[1]-dy,ext[1]+dy],'extreme_initial_share_max':1/(1+ext[0]-dx)}
        assert d['lost']+d['gain']+d['unknown']==len(pts)
        d['scale']=scaling(bands)
        d['best_spread_after_omitting']={str(k):trimmed(bands,k) for k in (1,2,3,5)}
        ret[str(pad)]=d
    return ret
