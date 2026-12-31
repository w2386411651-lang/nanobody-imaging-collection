from analysis import *
def get(kind):
    rows=read('source/'+('content' if kind=='Store2' else 'dual'))
    z={}
    for v in rows:
        t=int(v['month'])
        if not t:continue
        if kind=='Store2':g=v['id'].split('.')[0];a='d'
        else:g=v['table'];a='pm_'
        H=F('2.132') if kind=='Store1_EU'and t==1 and g=='22'else F(v['H'])
        z[g,t]=(F(v['R']),F(v[a+'R']),H,F(v[a+'H']))
    return z
def check(z,w,same=False,drop=None):
    R={}
    for key,(v,d,u,e)in z.items():
        if key[1]==drop:continue
        a=d*w+F(1,2000);b=e*w+F(1,2000)
        assert min(v-a,u-b)>0
        R[key]=((u-b)/(v+a),(u+b)/(v-a))
    g=sorted({i for i,t in R});T=sorted({t for i,t in R})
    assert len(g)==2 or len(T)<=2
    # Fixed row and column factors. With either two rows or two columns
    # intersecting the intervals for the ratio is exact.
    if same:
        a,i=max((max(R[u,t][0]for u in g)/min(R[u,t][1]for u in g),t)for t in T)
        return a<=1,i,i,a
    if len(g)==2:X=[(R[g[0],t][0]/R[g[1],t][1],R[g[0],t][1]/R[g[1],t][0],t)for t in T]
    elif len(T)==2:X=[(R[u,T[0]][0]/R[u,T[1]][1],R[u,T[0]][1]/R[u,T[1]][0],u)for u in g]
    else:return True,'','',F(0)
    a,i=max((x,t)for x,y,t in X);b,j=min((y,t)for x,y,t in X)
    return a<=b,i,j,a/b
def run():
    ans=[]
    for kind in ['Store1_US','Store1_EU','Store2']:
        z=get(kind)
        for same in [False,True]:
            for d in [None]+sorted({t for g,t in z}):
                passed,i,j,Q=check(z,0,same,d)
                low=-1;high=4000000
                while high-low>1:
                    mid=(high+low)//2
                    if check(z,F(mid,1000000),same,d)[0]:high=mid
                    else:low=mid
                assert check(z,F(high,1000000),same,d)[0]
                ok=check(z,1,same,d)[0]
                ans.append([kind,'shared_start'if same else 'separate',d or 'none',int(passed),int(ok),float(Q),i,j,max(0,low)/1e6,high/1e6])
    write('storage','study condition drop fits_rounding fits_unit max_ratio source1 source2 w_low w_high',ans)
if __name__=='__main__':run()
