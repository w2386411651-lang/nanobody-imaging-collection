"""Stand-alone rational-arithmetic proof from vector segments. Standard library only."""
from fractions import Fraction as F
from pathlib import Path
import json,sys
root=Path(__file__).resolve().parent
d=json.loads((root/'chart_paths.json').read_text(),parse_float=F)
W=F(987,1000)
lam=(205,228,234,250)
weights=(-2,-9,18,-7)
assert sum(weights)==sum(a*b for a,b in zip(weights,lam))==0
def horizontal(t):
    j=min(4,(t-200)//10)
    f=F(t-200-j*10,10)
    u=d['x'][j]*(1-f)+d['x'][j+1]*f
    v=d['x'][0]+F(t-200,50)*(d['x'][-1]-d['x'][0])
    return min(u,v),max(u,v)
def band(segments,t,r):
    l,h=horizontal(t);l-=r;h+=r;values=[]
    for path in segments:
        for (x,y),(u,v) in zip(path,path[1:]):
            if min(x,u)>h or max(x,u)<l:continue
            # At these four wavelengths the public PDF uses only line segments.
            if x==u:values.extend([y,v]);continue
            for p in (max(min(x,u),l),min(max(x,u),h)):
                values.append(y+(p-x)*(v-y)/(u-x))
    assert values
    return d['y'][4]-max(values)-r,d['y'][4]-min(values)+r
def contrast(segments,r=W/2):
    ints=[band(segments,t,r) for t in lam]
    lo=sum(min(w*a,w*b) for w,(a,b) in zip(weights,ints))/(18*W)
    hi=sum(max(w*a,w*b) for w,(a,b) in zip(weights,ints))/(18*W)
    return lo,hi,ints
def report():
    out={}
    for k in 'NDR':
        lo,hi,B=contrast(d['cd'][k])
        if k=='R':assert hi<F(-17,100)
        else:assert lo>(F(74,100) if k=='N' else F(19,100))
        out[k]={'contrast_strokes':[float(lo),float(hi)],
                'bands_pt':[[float(l),float(h)] for l,h in B]}
        print(k,'exact signs verified',round(float(lo),6),round(float(hi),6))
    return out
if __name__=='__main__':report()
