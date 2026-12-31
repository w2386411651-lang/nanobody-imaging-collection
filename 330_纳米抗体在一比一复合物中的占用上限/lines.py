"""Digitize the displayed curves of Figure 6. No conversion from pixels to molecular counts."""
from itertools import product
import numpy as np
from pypdf import PdfReader

def load_pdf(src):
    pdf=PdfReader(src)
    a,b=[np.array(pdf.pages[i].images[0].image.convert("RGB"),dtype=np.int16) for i in (29,30)]
    assert a.shape==(754,1894,3) and b.shape==(504,1445,3)
    return a,b

def runs(row):
    k=np.flatnonzero(row)
    return [(int(g[0]),int(g[-1])) for g in np.split(k,np.flatnonzero(np.diff(k)>1)+1) if len(g)]

def ticks(row,off):
    return [off+(l+r)/2 for l,r in runs(row)]

def fit(unit,px):
    assert len(unit)==len(px)
    k,c=np.polyfit(unit,px,1)
    err=max(abs(k*np.asarray(unit)+c-px))
    assert err<1
    return [float(k),float(c),float(err)]

def axes(a,code):
    m=(a<136).all(axis=2)
    x0,x1,ny,full={'B':(780,1274,13,1.2),'C':(1371,1886,21,1.)}[code]
    xt=ticks(m[686:694,x0:x1].sum(0)>=5,x0)
    yt=ticks(m[14:680,x0-8:x0-1].sum(1)>=4,14)
    x=fit(np.arange(1,4.1,.5),xt)
    y=fit(np.linspace(full,0,ny),yt)
    return dict(x=x,y=y,xt=xt,yt=yt)

def masks(a,code,d):
    R,G,B=a.transpose(2,0,1)
    if code=='B':
        return ((R-B>d)&(G-B>d//2)&(R-G>d//4),
                (B-G>d)&(B-R>d//3)&(G<115))
    return ((R-G>d)&(B-G>d//2)&(R-B>0),
            (G-R>d)&(B-R>d)&(G>135))

def curves(a,code,ax,d=70,how='mid'):
    k,c,_=ax['x']
    p=np.arange(int(k+c),int(np.ceil(4*k+c))+1)
    s=(p-c)/k
    region=a[26:682,p[0]:p[-1]+1]
    got=[]
    for mask in masks(region,code,d):
        center,span=np.full(len(p),np.nan),np.full(len(p),np.nan)
        for i,col in enumerate(mask.T):
            hits=runs(col)
            if not hits:continue
            if how=='long':
                l,r=max(hits,key=lambda x:x[1]-x[0])
            else:l,r=hits[0][0],hits[-1][1]
            center[i]=26+(l+r)/2
            span[i]=(r-l)/2
        bad=np.isnan(center)
        gaps=[(int(p[l]),int(p[r])) for l,r in runs(bad)]
        for v in (center,span):
            v[bad]=np.interp(p[bad],p[~bad],v[~bad])
        got.append((center,span,gaps))
    return s,got

def area(s,height,low,high):
    ss=np.r_[low,s[(s>low)&(s<high)],high]
    return float(np.trapezoid(np.interp(ss,s,height),ss))

def metrics(s,traces,ax,split=2.535,base=0,edge=0):
    z=ax['y'][1]+base
    def bins(trace):
        mid,span,_=trace
        h=np.maximum(z-mid+edge*np.where(s<split,span,-span),0.)
        return area(s,h,1,split),area(s,h,split,4)
    n0,n1=bins(traces[0]);g0,g1=bins(traces[1])
    n=n0+n1;g=g0+g1
    return dict(low=n0/n,high=n1/n,low_g=g0/g,signal_ratio=n/g,upper_ratio=n1/g1,
                visual_n=n/abs(ax['y'][0]),visual_g=g/abs(ax['y'][0]))

def bounds(values):
    return {k:[min(v[k] for v in values),max(v[k] for v in values)] for k in values[0]}

def integrate(a,code):
    ax=axes(a,code)
    s,t=curves(a,code,ax)
    center=metrics(s,t,ax)
    tests=[[],[],[]]
    for d,m in product((42,70,95),('mid','long')):
        xs,ys=curves(a,code,ax,d,m)
        for split,base,edge in product((2.35,2.5,2.535,2.65,2.75),(-4,-2,0,2,4),(-1,0,1)):
            v=metrics(xs,ys,ax,split,base,edge)
            tests[2].append(v)
            if abs(base)<=2:
                tests[1].append(v)
                if edge==0:tests[0].append(v)
    result=dict(axis=ax,central=center,missing=[g for _,_,g in t],cases=[len(q) for q in tests],
                variations=[bounds(q) for q in tests])
    trace=[[float(x),max(0.,ax['y'][1]-n),max(0.,ax['y'][1]-g)] for x,n,g in zip(s,t[0][0],t[1][0]) if 1<=x<=4]
    return result,trace
