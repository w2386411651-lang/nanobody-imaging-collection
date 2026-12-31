"""Retrospective readout of Fig 1. Pixel coordinates refer only to this published JPEG."""
import numpy as np
from pypdf import PdfReader
import logging
from math import floor,ceil

def get_image(path):
    logging.getLogger("pypdf").setLevel(logging.ERROR)
    page=PdfReader(path).pages[4]
    assert 'FIGURE 1.' in page.extract_text() and '350 s' in page.extract_text()
    hits=[item.image for item in page.images if item.image.size==(1400,1679)]
    assert len(hits)==1
    return np.min(np.array(hits[0].convert('RGB')),axis=2)

def runs(v,base=0):
    y=np.flatnonzero(v)
    return [(int(z[0])+base,int(z[-1])+base)
        for z in np.split(y,np.flatnonzero(np.diff(y)>1)+1) if z.size]

def mids(pts):
    return np.array([(a+b)/2 for a,b in pts])

def fit(values,positions):
    scale,zero=np.polyfit(values,positions,1)
    error=max(abs(scale*np.array(values)+zero-positions))
    assert error<.65
    return [float(zero),float(scale),float(error)]

def axes(g):
    out={}
    for name,l,t,base,a,b in [('B',898,48,428,887,1388),('C',138,599,979,125,629),
                               ('D',934,599,979,928,1371),('E',152,1156,1557,147,633)]:
        xs=mids(runs((g[t+4:t+17,a:b]<135).sum(0)>=10,a))
        ys=mids(runs((g[t-5:base+10,l+2:l+16]<140).sum(1)>=10,t-5))
        if name in ('B','C'):
            out[name]=dict(x=fit(np.arange(6)*200,xs[:6]),y=fit([200,150,100,50,0],ys[1:]))
        elif name=='D':
            out[name]=dict(x=fit(np.arange(5)*50,xs),y=fit(np.arange(6,-1,-1)*20,ys))
        else:
            out[name]=dict(y=fit(np.arange(5,-1,-1)*20,ys[1:]))
    # F has small margins above 100% and below zero. Tick marks, not the box.
    out['F']=dict(y=fit(np.arange(5,-1,-1)*20,np.array([1154,1236,1318,1399,1481,1563])))
    return out

def units(px,axis):return (np.asarray(px)-axis[0])/axis[1]

def dots(g,ax,cut=140):
    centers=[]
    for x,y in [(1075,947),(1166,884),(1230,821),(1281,757),(1323,694),(1343,662)]:
        valid=[]
        for row in g[y-6:y+7]:
            valid.extend((a+b)/2 for a,b in runs(row[x-15:x+16]<cut,x-15)
                         if b-a>18 and a>x-15 and b<x+15)
        assert len(valid)>=8
        centers.append(np.median(valid))
    eps=[]
    for x,y in [(169,1189),(293,1216),(346,1247),(400,1299),
                (453,1389),(507,1501),(560,1543),(614,1557)]:
        valid=[]
        for col in g[y-14:y+15,x-6:x+7].T:
            ys=np.flatnonzero(col<cut)+y-14
            if len(ys)>0 and ys[-1]-ys[0]>=20:
                valid.append(.5*(ys[-1]+ys[0]))
        assert len(valid)>=10
        eps.append(np.median(valid))
    return units(centers,ax['D']['x']),units(eps,ax['E']['y'])

def verticals(g):
    out={}
    for name,left,right,top,bot in [('B',1040,1070,60,420),('C',280,310,610,970)]:
        q=runs((g[top:bot,left:right]<140).sum(0)>135,left)
        assert len(q)==1
        out[name]=q[0]
    return out

class Trace:
    def __init__(self,g,ax,panel,cut=140):
        self.id=panel
        self.g,self.axis,self.cut=g,ax[panel],cut
        self.n=6 if panel=='B' else 9
        self.a,self.b=(72,425) if panel=='B' else (620,975)
        v=verticals(g)[panel]
        self.blind=(v[0]-1,v[1]+1)
        self.first,self.last=(986,1064) if panel=='B' else (225,305)
        self.ink={}
        for x in range(self.first,self.last+1):
            if self.blind[0]<x<self.blind[1]:continue
            bands=runs(g[self.a:self.b,x]<cut,self.a)
            if len(bands)!=self.n:continue
            self.ink[x]=np.array(bands,dtype=float)
        self.good=sorted(self.ink)
    def xy(self,time):
        return self.axis['x'][0]+time*self.axis['x'][1]
    def pair(self,time):
        x=self.xy(time)
        a=max(j for j in self.good if j<=x)
        b=min(j for j in self.good if j>=x)
        return a,b,x
    def val(self,time):
        a,b,x=self.pair(time)
        if a==b:y=self.ink[a].mean(axis=1)
        else:y=(self.ink[a]*(b-x)+self.ink[b]*(x-a)).mean(axis=1)/(b-a)
        return units(y,self.axis['y'])
    def band(self,time,pad):
        # Include both shoulders of any obscured region. Allow extra displacement
        # independently along both axes, plus one pixel for axis/line localization.
        x=self.xy(time)
        sx=pad+1
        a=max(j for j in self.good if j<=x-sx)
        b=min(j for j in self.good if j>=x+sx)
        selected=np.array([self.ink[j] for j in self.good if a<=j<=b])
        assert a<=x<=b
        low=units(selected[:,:,1].max(axis=0)+sx,self.axis['y'])
        high=units(selected[:,:,0].min(axis=0)-sx,self.axis['y'])
        return low,high
    def visible_at(self,time):
        x=round(self.xy(time))
        z=self.a if time>=195 else (210 if self.id=='B' else 770)
        return len(runs(self.g[z:self.b,x]<self.cut,z))

def sixth(g,ax):
    # Partial overlay of symbols: report only the hollow circle and the
    # visible triangle, not a numerical estimate of every underlying series.
    assert (g[1435:1439,1266:1281]<140).sum()>=15
    assert (g[1499:1502,1264:1282]<140).sum()>=20
    y=ax['F']['y']
    def band(a,b):return units([b,a],y).tolist()
    return dict(circle_center=float(units(1452,y)),circle_with_bars=band(1436,1469),
                triangle_visible_span=band(1480,1503),
                triangle_marker_center=float(units(1494,y)))
