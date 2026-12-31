"""Audit the arithmetic and visibility of published Figure 2. No identity reconstruction."""
import numpy as np
from fractions import Fraction as Q
from pypdf import PdfReader
from area import runs,fit
from math import floor
N=68
# Text checked manually in the PDF, PMC XML and separate panel JPEG. Red then orange.
labels={'A':('22.1','58.8'),'B':('2.0','15.6'),'C':('1.5','4.4')}

def round1(v):
    return (10*v+Q(1,2)).__floor__()/10

def eligible(n,s):
    # exact half-up in percent units
    target=int(Q(s)*10)
    lo=max(0, -(-n*(2*target-1)//2000))
    hi=min(n,(n*(2*target+1)-1)//2000)
    return list(range(lo,hi+1))

def alternatives():
    one,two=labels['B']
    def both(n):return eligible(n,one) and eligible(n,two)
    n=next(i for i in range(1,1001) if both(i))
    return dict(up_to_68={s:[[k,n] for n in range(1,69) for k in eligible(n,s)] for s in (one,two)},
                smallest_common=[n,eligible(n,one),eligible(n,two)],
                first_equal_multiple=next(i for i in range(1,21) if both(68*i)),
                nearest_68=[min((abs(Q(j*100,68)-Q(s)),j) for j in range(69))[1] for s in (one,two)])

def analyze(path):
    im=PdfReader(path).pages[2].images[0].image.convert('RGB')
    assert im.size==(1900,561)
    r,g,b=np.asarray(im).transpose(2,0,1)
    ticks=np.array([(a+b)/2 for a,b in runs(np.where((g[471:480]<180).sum(axis=0)>=8)[0])])
    assert len(ticks)==18
    # Hue away from black/type; require long vertical run across label interruption.
    red=(r>190)&(g<110)&(b<110)
    orange=(r>200)&(g>=110)&(g<=210)&(b<115)
    def centers(mask):
        return [(i+j)/2 for i,j in runs(np.flatnonzero(mask[60:399].sum(axis=0)>260))]
    reds=centers(red)
    oranges=[x for x in centers(orange) if min(abs(x-y) for y in reds)>2]
    assert len(reds)==len(oranges)==3
    out={}
    for i,(key,ints,loc) in enumerate([('A',np.arange(7)*10,ticks[:7]),('B',np.arange(3,7)*10,ticks[7:11]),
                                        ('C',np.arange(7)*10,ticks[11:])]):
        slope,intercept,res=fit(ints,loc)
        assert res<.5
        group={'fit':[slope,intercept,res],'ticks':loc.tolist()}
        for color,pos,s in zip(('red','orange'),(reds[i],oranges[i]),labels[key]):
            at=(pos-intercept)/slope
            count=lambda p:sum(intercept+slope*j>p for j in range(1,69))
            k=count(pos)
            rec={'label':s,'matches_68':eligible(68,s),'vertical_px':pos,'rank':at,
                 'columns_to_right':k,'percent_by_grid':round1(Q(100*k,N)),
                 'times_068':round1(Q(68*k,100))}
            for tol in (2,4):
                # The tolerance covers relative marker/tick displacement, plus residual allowance.
                h=tol+.5
                rec['grid_'+str(tol)]=[count(pos+h),count(pos-h)]
            if key=='B':
                marked=[]
                for j in range(1,69):
                    u=round(intercept+slope*j)
                    if u<=pos:continue
                    sl=np.s_[450:459,u-3:u+4]
                    z=(red if color=='red' else orange)[sl]
                    marked.append(int(z.sum()))
                rec['visible_thresholds']={str(t):sum(v>=t for v in marked) for t in (12,16,20)}
                rec['visible_baseline']=sum(v>=16 for v in marked)
            group[color]=rec
        out[key]=group
    return {'panels':out,'denominators':alternatives(),'supplement_fig_S1':[68,68],'supplement_fig_S2':[15,39]}
