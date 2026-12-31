"""Figure 7 pixel and unit consistency. The last overlapping B markers are not paired individually."""
import numpy as np
from lines import fit,ticks
from math import log10

def axes(a):
    b=a.mean(axis=2)<115
    out={}
    for label,l,r,xx,yy in [('A',157,727,np.arange(13)/10,3.2-np.arange(6)/10),
                            ('B',870,1395,[-1,0,1,2],1.1-np.arange(12)/10)]:
        xt=ticks(b[405:413,l-2:r].sum(0)>=6,l-2)
        yt=ticks(b[15:405,l-12:l-4].sum(1)>=6,15)
        out[label]=dict(x=fit(xx,xt),y=fit(yy,yt),xt=xt,yt=yt)
    return out

def read_dots(a,thr=140,r=6.):
    # Full disks inside dark strokes. Avoid axes and type. Nearby core pixels form one region.
    dark=a.mean(axis=2)<thr
    y,x=np.where(dark)
    window=(((x>202)&(x<713))|((x>895)&(x<1370)))&(y>38)&(y<381)
    x,y=x[window],y[window]
    for i in range(-7,8):
        for j in range(-7,8):
            if i*i+j*j<=r*r:
                keep=dark[y+i,x+j]
                x,y=x[keep],y[keep]
    data=set(zip(map(int,x),map(int,y)))
    out=[]
    while data:
        nodes=[min(data)]
        data.remove(nodes[0])
        for u,v in nodes:
            for i in range(-3,4):
                for j in range(-3,4):
                    if i*i+j*j<=10 and (i+u,j+v) in data:
                        data.remove((i+u,j+v))
                        nodes.append((i+u,j+v))
        out.append(tuple(map(float,np.mean(nodes,axis=0))))
    return [sorted([p for p in out if p[0]<800]),sorted([p for p in out if p[0]>800])]

def linear_range(x,y,pad):
    # Pixel rectangles can be traversed by a line of non-negative slope iff the intercept bands meet.
    lower,upper=0.,float('inf')
    for i in range(len(x)):
        for j in range(len(x)):
            a=x[i]-x[j]+2*pad;b=y[i]-y[j]-2*pad
            if a>0:lower=max(lower,b/a)
            elif a<0:upper=min(upper,b/a)
            elif b>0:return None
    if lower>upper:return None
    d=max(y[i]-pad-lower*(x[i]+pad) for i in range(len(x)))
    return [lower,upper,d]

def baseline(y,c,top,pad):
    # Affine response y=b+(top-b)*q, q is occupied component per total sfGFP.
    # For a fixed b, the smallest possible monotone response is a running maximum.
    low=max([0]+[(v-pad-top*w)/(1-w) for v,w in zip(y,c) if w<1])
    high=min(y)+pad
    candidate=np.maximum.accumulate(np.maximum(np.asarray(y)-pad,low))
    if low>high or low>=top or np.any(candidate>np.asarray(y)+pad+1e-12):return None
    f=(candidate-low)/(top-low)
    assert np.all(f<=np.array(c)+1e-10)
    return dict(baseline=[low,high],example=f.tolist())

def first(test):
    lo,hi=0.,60.
    assert test(hi) is not None
    for _ in range(55):
        x=(lo+hi)/2
        if test(x) is None:lo=x
        else:hi=x
    return hi

def analyze(a,concs):
    axes7=axes(a)
    A,B=read_dots(a)
    assert len(A)==14 and len(B)==12
    stable=[]
    for thr,r in ((70,6),(140,6.5),(200,6.5),(140,7.)):
        left,right=read_dots(a,thr,r)
        assert len(left)==14 and len(right)>=10
        pairs=list(zip(left,A))+list(zip(right[:9],B[:9]))
        stable.append(max(max(abs(s-u),abs(t-v)) for (s,t),(u,v) in pairs))
    def convert(dots,code):
        (sx,ox,_),(sy,oy,_)=axes7[code]['x'],axes7[code]['y']
        return [[((x-ox)/sx if code=='A' else 10**((x-ox)/sx)),(y-oy)/sy] for x,y in dots]
    a1,b1=convert(A,'A'),convert(B,'B')
    sx,ox,_=axes7['A']['x']
    k,l,_=axes7['B']['x']
    h=abs(axes7['B']['y'][0])
    xpos={'ratio':[c/100 for c in concs],
          'mixture':[c/(c+100) for c in concs],
          'empirical':[c/min(c+1,100) for c in concs]}
    err={name:[abs(x*sx+ox-u) for x,(u,_) in zip(seq,A)] for name,seq in xpos.items()}
    err['B_log']=[abs(log10(x)*k+l-u) for x,(u,_) in zip(concs[:9],B[:9])]
    yvals=[y for x,y in b1[:9]]
    caps=xpos['ratio'][:9]
    robust={}
    for px in (2,4,8,12):
        # Absolute sfGFP denominator tested once at declared values, once using expanded plot x.
        bad=[i+1 for i,(v,m) in enumerate(zip(yvals,caps)) if v-px/h>m]
        flex=[i+1 for i,(x,y) in enumerate(b1[:9]) if y-px/h>x*(10**(px/k))/100]
        xend,yend=b1[-1]
        robust[str(px)]=dict(incompatible=bad,plot_only=flex,
            right_min=xend*10**(-px/k),right_low=yend-px/h,
            bound_per_nb=100/(xend*10**(-px/k)),
            affine=linear_range([-y for x,y in A[:9]],[-y for x,y in B[:9]],px),
            fixed_top=baseline(yvals,caps,1.,px/h),relaxed_top=baseline(yvals,caps,1.1,px/h))
    needs={str(t):first(lambda eps:baseline(yvals,caps,t,eps/h)) for t in [1.,1.1]}
    affine=first(lambda eps:linear_range([-y for x,y in A[:9]],[-y for x,y in B[:9]],eps))
    return dict(axis=axes7,A=A,B=B,a1=a1,b1=b1,errs=err,expected=xpos,stable=stable,
                sensitivity=robust,minimum_px=needs,linear_px=affine)

def optical(z,px,allow_offset):
    # One molecule in the occupied state can contribute a different amount of light.
    # Fit no binding constant. Only test feasibility under conservation and monotonicity.
    y=np.array([v for x,v in z['b1'][:9]])
    cap=np.array(z['expected']['ratio'][:9])
    d=px/abs(z['axis']['B']['y'][0])
    b=float(min(y)+d) if allow_offset else 0.
    light=np.maximum.accumulate(np.maximum(0,(y-d-b)/(1-b)))
    if np.any(b+(1-b)*light>y+d+1e-10):return None
    req=light*(1-cap)/(cap*(1-light))
    k=max(1.,float(max(req)))
    p=light/(k-(k-1)*light)
    assert np.all(p<=cap+1e-10)
    return dict(minimum=k,base=b,values=p.tolist(),signals=(b+(1-b)*light).tolist())
