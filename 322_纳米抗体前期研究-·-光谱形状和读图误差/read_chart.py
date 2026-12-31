"""Read public chart ink only. Do not fill hidden sections."""
from pathlib import Path
from PIL import Image
import numpy as np,hashlib
def source(path,sha):
    p=Path(path);assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    return np.asarray(Image.open(p).convert('RGB'),dtype=int)
def ike(p,web=False):
    return source(p,'fceebadc26f1fcf961bb4b44d4cc4080329ef8f2771bc50849f71a33366f388e' if web else '6fb17a5efbd0a66381005375dc42af4caf8e2900f14f155be21c3caccde1a610')
def arc(p):return source(p,'1badc45dd5aec5a382be3f886244d4b8ff58966022936daea7018db08451170c')
def prepare(im,panel,variant=0):
    web=im.shape[1]==786
    if panel in ('I-C','I-D'):
        if web:
            x0,x1=(93.5,359) if panel=='I-C' else (501.6,766.8)
            y0,dy,top,end,cut=468.4,5.0,369,489,444
        else:
            x0,x1=(140.6,539.1) if panel=='I-C' else (753.3,1151.6)
            y0,dy,top,end,cut=704.2,7.495,555,735,668
        left,right=200,260
    else:
        x0,x1,y0,dy,top,end,left,right={
            'P-B':(1226.5,1934.5,419.5,19.5,89,555,190,250),
            'P-C':(187.5,904.5,970.,39.5,774,1246,180,280),
            'P-D':(1215.5,1932.5,1111.5,13.56,774,1246,180,280)
        }[panel]
    l=int(x0);r0=int(x1)+1
    rgb=im[top:end,l:r0]; r,g,b=rgb.transpose(2,0,1)
    y=np.arange(top,end)[:,None];x=np.arange(l,r0)[None,:]
    chrom=np.ptp(rgb,axis=2)
    t=np.maximum(1,chrom)
    good=chrom>=(42 if web else 65)+variant
    if panel.startswith('I'):
        good=good&~((x>x0+(x1-x0)*.615)&(y<cut))
        # Reference, green, blue, turquoise and magenta. Discard ambiguous pixels.
        masks=[(r>b)&(r>g)&((b-g)/t<.33)&(abs(g-b)/t<.48),
               (g>r)&(g>b)&((g-r)/t>.46)&((g-b)/t>.54),
               (b>g)&(g>r)&((b-g)/t>.30)&((g-r)/t>.19),
               (g>r)&(b>r)&(abs(g-b)/t<.20),
               (g<r)&(g<b)&(abs(b-r)/t<.38)]
    else:
        if panel=='P-B': good=good&~((x>=1670)&(x<1760)&(y<310))
        if panel=='P-C': good=good&~((x>=705)&(x<790)&(y>1080))
        if panel=='P-D': good=good&~((x>=1590)&(x<1680)&(y<990))
        masks=[(r>g)&(r>b)&(abs(g-b)/t<.30),(b>g)&(r>g)&(abs(b-r)/t<.50),
               (b>g)&(g>r)&((b-g)/t>.24)&((g-r)/t>.20)]
        if panel=='P-C':masks=masks[:2]
    full=np.stack([good&m for m in masks])
    assert full.sum(0).max()<=1
    return full,(x0,x1,y0,dy,top,left,right,l)
def read(prep,lams,width=1,pad=.5,min_ink=1):
    marks,(x0,x1,y0,dy,top,left,right,l)=prep
    u=np.rint(x0+(x1-x0)*(np.asarray(lams)-left)/(right-left)).astype(int)
    result=np.full((len(u),len(marks),2),np.nan)
    for i,x in enumerate(u):
        v=marks[:,:,max(x-width-l,0):x+width+1-l]
        for j,mask in enumerate(v):
            a=np.nonzero(mask)[0]+top
            if len(a)>=min_ink:
                result[i,j]=[(y0-max(a)-pad)/dy,(y0-min(a)+pad)/dy]
    return result
def span(box):
    lo,hi=box.T
    # Order is 205, 228, 234, 250 nm
    c=np.array([-2,-9,18,-7])/18
    return [float(np.minimum(lo*c,hi*c).sum()),float(np.maximum(lo*c,hi*c).sum())]
