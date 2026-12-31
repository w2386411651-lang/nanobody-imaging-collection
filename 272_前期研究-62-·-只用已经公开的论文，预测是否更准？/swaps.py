"""Swap one founding paper with one later paper and score retained targets."""
from paths import *
def swaps():
    g,_=edges(MAIN,5)
    rows=[]
    for i in range(5):
        for j in range(5,15):
            S=31;B=(1<<i)|(1<<j)
            D=[[(0,0)]*4]
            for s in range(1,1024):
                costs=[]
                sub=s
                while sub:
                    b=sub&-sub;sub-=b;v=b.bit_length()-1+5
                    m=s^b;t=S|(m<<5)
                    p=g[t][v][0]
                    y=g[t if m>>(j-5)&1 else t^B][i if v==j else v][0]
                    if m>>(j-5)&1:assert p==y
                    w=(y,p if v!=j else 0,y if v!=j else 0,y-p if v!=j else 0)
                    costs.append([(a+h,c+h)for (a,c),h in zip(D[m],w)])
                D.append([(min(a for a,b in z),max(b for a,b in z))for z in zip(*costs)])
            r=dict(early=i+1,later=j+1)
            for k,(l,h),n in zip(('new10','old9','new9','gap9'),D[-1],(10,9,9,9)):
                r[k+'_lo']=F(l,n*R);r[k+'_hi']=F(h,n*R)
                if k!='gap9':assert abs(l)>5 and abs(h)>5
            assert r['gap9_lo']<=0<=r['gap9_hi']
            rows.append(r)
    save('swaps',rows)
    for k in ('new10','old9','new9','gap9'):
        print(k,'pos neg cross zero',*[sum(l[k+'_lo']>0 for l in rows),sum(l[k+'_hi']<0 for l in rows),sum(l[k+'_lo']<0<l[k+'_hi'] for l in rows),sum(l[k+'_lo']*l[k+'_hi']==0 for l in rows)])
    rev=[r for r in rows if r['new10_hi']<0]
    assert len(rev)==7
    for v in rev:print(v['early'],v['later'],[round(float(z),2) for z in list(v.values())[2:]])
if __name__=='__main__':swaps()
