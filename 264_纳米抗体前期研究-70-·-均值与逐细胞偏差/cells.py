from analysis import *
from statistics import median
def fi(v):return F(v)if v else None
D={(r['group'],int(r['sec'])):([fi(r['s'+str(i)])for i in range(1,(2 if r['group']=='P' else 11))],fi(r['bg']))for r in read('source/gil')}
win={'L':(0,600,1200),'S':(0,200,480),'P1':(420,1200,2160),'P2':(2520,3240,3720)}
def window(g,t,n,corr):
    L=[D[g[0],t+20*i]for i in range(n)]
    assert not corr or all(b!=None for row,b in L)
    return [sum(row[j]-(b if corr else 0)for row,b in L)/n for j in range(len(L[0][0]))]
def get(g,at=None,corr=True,n=3):
    return list(zip(*(window(g,t,n,corr) for t in at or win[g])))
def base(z):return [(F(100),100*h/a,100*c/a)for a,h,c in z]
def mean(Z):return [sum(k)/len(Z)for k in zip(*Z)]
def stats(z):
    u,v,w,t=combine(z)
    um,vm,wm,tm=lengths(mean(z))
    rev=[int(abs(c-a)<=5 and abs(h-a)>5) for a,h,c in z]
    n=sum(abs(h-a)>5 for a,h,c in z)
    L,Q,R=mean(z)
    return [len(z),float(Q),float(R),*map(float,(u,v,w,t)),S(t/u),S(1-w/u),S((v-t)/u),S(tm/um),S(1-wm/um),n,sum(rev)]
def stages(g):
    a,h,c=win[g]
    yield 'main',get(g)
    yield 'raw',get(g,corr=False)
    for delta in [-20,20]:
        yield 'C'+str(delta),get(g,(a,h,c+delta))
        yield 'H'+str(delta),get(g,(a,h+delta,c))
    for i in range(3):
        yield 'single'+str(i+1),get(g,[t+20*i for t in (a,h,c)],n=1)
    if g in ('L','S'):
        for i in range(10):yield 'omit'+str(i+1),[x for j,x in enumerate(get(g))if j!=i]
def qtiles(z):
    a=sorted(q for r in z for q in r)
    b,c=[(a[i-1]+a[i])/2 for i in (10,20)]
    return [tuple(0 if x<=b else 1 if x<=c else 2 for x in r)for r in z]
def band(z,k):
    return [tuple(0 if x<100-k else 2 if x>100+k else 1 for x in r)for r in base(z)]
if __name__=='__main__':
    rows=[];signal=[];cats=[];alignment=[]
    for g in win:
        for desc,m in stages(g):
            rows.append([g,desc,*stats(base(m))])
            if desc!='main':continue
            for j,vals in enumerate(base(m),1):
                u,v,w,t=lengths(vals)
                signal.append([g,j,*pack(vals),float(u),float(v),float(w),float(t),S(t/u),S(1-w/u)])
            if g not in ('L','S'):continue
            for tag,k in [('tertiles',0),('pct2',2),('pct5',5),('pct10',10)]:
                cat=qtiles(m)if not k else band(m,k)
                cats.extend([g,tag,i,*v]for i,v in enumerate(cat,1))
    for (g,t),(sig,bg)in D.items():
        if g not in 'LS':continue
        for adj in [False,True]:
            if adj and bg==None:continue
            d=window(g,0,3,adj)
            ref=window(g,t,1,adj)
            alignment.append([g,t,int(adj),float(sum(100*x/y for x,y in zip(ref,d))/len(d))])
    write('cells','group test n H_mean C_mean U V W T matched_R matched_net matched_new average_R average_net left_initial_band returned_band',rows)
    write('individual','group id A H C U V W T R net',signal)
    write('classes','group scale id A H C',cats)
    write('timelines','group sec adjusted normalized_mean',alignment)
    print('Matched frames and means',len(signal))
