"""Simultaneous rounding boxes and unidentified observations, in percentage points."""
from uncertainty import *
from collections import Counter
def patterns():
    c=Counter()
    for rows,_ in orders('both'):
        tr,te=rows[:8],rows[8:];a={x.key:x for x in rows}
        pairs=[(i.y-j.y,i.key,j.key) for i in tr for j in tr if le(i,j,'TS')]
        pairs.sort(reverse=True)
        assert pairs[0][1:]==('A4','A5') and pairs[0][0]-pairs[1][0]>1.1
        keys=[]
        for i,r in enumerate(te):
            L=sorted([(q.y,q.key) for q in tr if le(q,r,'TS')],reverse=True)
            H=sorted([(q.y,q.key) for q in tr if le(r,q,'TS')])
            assert not L if i<5 else L[0][1]=='A8'
            if H:
                assert H[0][1] in (['A5','A10'] if i==1 else ['A5'] if i==5 else ['A10'])
                assert len(H)==1 or H[1][0]-H[0][0]>1.1
            else:assert i==5
            keys.append(H[0][1] if H else 'cap')
        c[(keys[1],keys[5])]+=1
    return c
def vals(k,h,training,cap):
    a,b,c,d=training
    e=(a-b)/2
    f=(c+e)/2
    g=(b+e)/2 if k=='A5' else f
    j=(d-e+(cap if h=='cap' else b+e))/2
    return [f,g,f,f,f,j]
def compare(z,s,y):
    return (mae(z,y)-mae(s,y))
def box(train):
    return [(r.y-(.5 if r.y==100 else .05),min(100,r.y+.05)) for r in train]
def critical():
    choices=patterns()
    boxA=box([a[3],a[4],a[9],a[7]])
    co=[1,-1,-1,-1,1,1]
    out=[];detail=[];cert=[]
    for flag in ('display','rounded'):
        ds=.05 if flag=='rounded' else 0
        tr=list(it.product(*boxA)) if ds else [(100,64.9,55.5,79.9)]
        s=[r.s-f*ds for r,f in zip(B+extra,co)]
        for cap in sorted({100+k*.25 for k in range(81)}|{102.65,103.9}):
            candidates=[]
            for (k,h),freq in sorted(choices.items()):
                options=[]
                for parm in tr:
                    z=vals(k,h,parm,cap)
                    # Four known observations stay on the same side of both predictions.
                    for i,x in enumerate(B):
                        if i==0:assert x.y-ds>max(z[i],x.s+ds)
                        else:assert x.y+ds<min(z[i],x.s-ds)
                    assert all(z[i]>(B+extra)[i].s+ds and z[i]<100 for i in [4,5])
                    y=[r.y for r in B]+[100,100]
                    diff=compare(z,s,y)
                    simple=(sum(j*v for j,v in zip(co,s))+z[1]-z[5])/6
                    assert abs(simple-diff)<1e-8
                    options.append((diff,parm))
                diff,pr=min(options)
                detail.append([flag,cap,k,h,freq,diff,*pr])
                candidates.append((diff,k,h,pr))
            diff,k,h,pr=min(candidates)
            out.append([flag,cap,diff,k,h])
            if cap in [100,102.65,103.9,120]:
                z=vals(k,h,pr,cap)
                y=[r.y for r in B]+[100,100]
                cert.append([flag,cap,*pr,mae(z,y),mae(s,y),diff])
    save('boundary','box cap guaranteed_difference upper_B2 upper_B7',out)
    save('branches','box cap upper_B2 upper_B7 orders guaranteed_difference y_A4 y_A5 y_A10 y_A8',detail)
    save('examples','box cap y_A4 y_A5 y_A10 y_A8 mae_TS mae_copy difference',cert)
    print('Active endpoints over all admissible orders:',dict(choices))
if __name__=='__main__':critical()
