"""Anonymous numerical score comparisons. Standard library."""
from pathlib import Path
from collections import defaultdict,Counter
from itertools import combinations,permutations
from statistics import fmean as avg
from math import fsum,sqrt
import csv
root=Path(__file__).resolve().parent
def read(name):
    with (root/(name+'.csv')).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def fmt(x):return ('0' if abs(x)<1e-10 else format(x,'.12g')) if isinstance(x,float) else str(x)
def write(name,head,vals):
    with (root/(name+'.csv')).open('w',encoding='utf8',newline='')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(head.split())
        for r in vals:
            assert len(head.split())==len(r),r
            w.writerow(map(fmt,r))

from fractions import Fraction as F
from math import lcm,factorial,ceil
from itertools import product
def out(name,rows):
    z=list(rows)
    assert all(list(r)==list(z[0])for r in z)
    write(name,' '.join(z[0]),[r.values()for r in z])

from functools import lru_cache
def S(x):return float(100*x) if x!=None else ''
def pack(rows):return [float(t)for t in rows]
P='AHC'
yr={(int(q['nm']),int(q['radius']),q['mask'],q['phase']):q for q in read('source/yang')}
orr={(int(q['nm']),q['mask'],q['phase']):q for q in read('source/olichon')}
def yb(rad=3,mask='color',e=2,missing='omit'):
    box={}
    for j in range(200,246):
        intervals=[]
        for ch in P:
            r=yr[j,rad,mask,ch]
            if not int(r['hits']):
                if missing=='omit':continue
                if missing=='axis':
                    intervals.append((F(586),F(1069)))
                    continue
                if missing=='ink':r=yr[j,rad,'ink',ch]
                else:raise ValueError(missing)
            intervals.append((F(r['low'])-e,F(r['high'])+e))
        if len(intervals)==3:box[j]=tuple(intervals)
    return box
def ob(mask='half'):
    d={}
    for j in range(200,251):
        v=[orr[j,mask,ch] for ch in P]
        if all(int(r['hits']) for r in v):d[j]=tuple((F(r['low']),F(r['high']))for r in v)
    return d
def cut(d,f):return {j:v for j,v in d.items()if f(j)}
def lengths(p):
    a,h,c=p
    u,v,w=abs(a-h),abs(h-c),abs(c-a)
    t=min(u,v)if(a-h)*(c-h)>0 else F(0)
    assert 2*t==u+v-w
    return u,v,w,t
def combine(ps):
    return tuple(map(sum,zip(*(lengths(x)for x in ps))))
def mid(d):return {j:tuple((a+b)/2 for a,b in r)for j,r in d.items()}
@lru_cache(None)
def verts(v):
    knots=sorted(set(t for r in v for t in r))
    cand={}
    for p in product(*[[t for t in knots if a<=t<=b]for a,b in v]):
        u,s,w,t=lengths(p);cand[u,t]=p
    return tuple((u,t,p)for (u,t),p in sorted(cand.items()))
def frac(B,sign):
    r=F(1,2)
    for it in range(100):
        chosen={j:max(verts(v),key=lambda u:(sign*(u[1]-r*u[0]),u[0])) for j,v in B.items()}
        den,num=map(sum,zip(*[p[:2]for p in chosen.values()]))
        if den==0:
            if it:return old
            r=F(0 if sign>0 else 1);continue
        old=(num/den,{j:p[2]for j,p in chosen.items()})
        if r==num/den:return old
        r=num/den
    raise ArithmeticError
def span(B):
    return sum(max(F(0),a[0]-h[1],h[0]-a[1])for a,h,c in B.values())
def centers(d):
    p=mid(d)
    u,v,w,t=combine(p.values())
    if u<=0:return [0,0,0,0,'','','','']
    q=[sum(i)/len(p)for i in zip(*p.values())]
    u0,v0,w0,t0=combine([tuple(x-m for x,m in zip(z,q))for z in p.values()])
    return [*pack([u,v,w,t]),S(t/u),S(1-w/u),S((v-t)/u),S(t0/u0)if u0 else '']

def mix(B):
    # minimize max of lines over 0..1 via upper envelope
    ls=[(F(0),F(0),0)]
    for j,((a,A),(h,H),(c,C)) in B.items():
        ls.extend([(a-h,h-C,j),(H-A,c-H,j)])
    L,R=F(0),F(1)
    ids=[0,0]
    hull=[]
    for m,b,i in sorted(ls,key=lambda x:(x[0],-x[1])):
        if hull and hull[-1][0]==m:continue
        while hull:
            u,v,j,s=hull[-1]
            q=(v-b)/(m-u)
            if len(hull)==1 or q>s:break
            hull.pop()
        hull.append((m,b,i,q if hull else None))
        if m>0 and -b/m<R:R=-b/m;ids[1]=i
        if m<0 and -b/m>L:L=-b/m;ids[0]=i
    cand=[F(0),F(1)]+[t for m,b,j,t in hull if t!=None and 0<t<1]
    val,x=min((max(m*t+b for m,b,j in ls),t)for t in cand)
    assert val>=0
    if val==0:assert L<=R
    return [S(L) if not val else '',S(R) if not val else '',S(x),float(val/2),*ids]
def panels():
    for m in ['color','loose','supported']:
        for rad in [2,3,4]:
            for e in [0,2,4]:
                for missing in ['omit','axis','ink']:
                    b=yb(rad,m,e,missing)
                    yield 'Y_%s_%s_%s_%s'%(m,rad,e,missing),b,1
    yield 'Y_ink',yb(3,'ink',2),1
    for m in ['ticks','ends','half','full']:
        yield 'O_'+m,ob(m),987
        yield 'O_'+m+'_245',cut(ob(m),lambda j:j<=245),987
    for s,b,u in [('Y',yb(),1),('O',ob(),987)]:
        for st in range(200,250,10):
            yield s+'_band_'+str(st),cut(b,lambda j:st<=j<st+10 or st==240 and j==250),u
        for k in [2,5]:
            for a in range(k):yield s+'_stride_'+str(k)+'_'+str(a),cut(b,lambda j:j%k==a),u
        for j in b:yield s+'_drop_'+str(j),cut(b,lambda t:t!=j),u
if __name__=='__main__':
    z=[];cert=[];waves=[]
    for name,b,unit in panels():
        if not b:continue
        x,lp=frac(b,-1);y,hp=frac(b,1)
        assert 0<=x<=y<=1
        a=mix(b)
        a[3]/=unit
        z.append([name,len(b),float(span(b)),S(x),S(y),*centers(b),*a])
        if name in ('Y_color_3_2_omit','O_half','Y_color_3_2_axis','Y_loose_3_2_omit','O_full'):
            for endpoint,r,point in [('min',x,lp),('max',y,hp)]:
                cert.extend([name,endpoint,r,j,*p]for j,p in point.items())
            for j,(A,H,C) in b.items():
                waves.append([name,j,*pack(A+H+C),*pack(mid({j:b[j]})[j])])
    write('spectra','panel n minDenom lower upper midU midV midW midT midReturn midNet midNew centeredReturn fit_lo fit_hi best_fit extra_error lower_nm upper_nm',z)
    write('attained','panel end ratio nm A H C',cert)
    write('waves','panel nm A_low A_high H_low H_high C_low C_high A_mid H_mid C_mid',waves)
    print('Panels',len(z))
