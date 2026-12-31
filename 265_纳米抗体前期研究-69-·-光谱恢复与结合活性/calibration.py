from analysis import *
from statistics import median
A=read('source/a');B0=read('source/b')
assert list(A[0].values())[1:]==list(B0[5].values())[1:]
rows0={k+r['row']:(F(r['cd_percent']),F(r['activity_percent']))for k,t in [('A',A),('B',B0)]for r in t if r['activity_percent']!='ND' and not(k=='B' and r['row']=='6')}
assert len(rows0)==13
def margin(i):return F(1,2)if rows0[i][1]==100 else F(1,20)
def error(S,L,delta=0,rounding=0):
    cases=[]
    for i,j in combinations(S,2):
        x,y=rows0[i];u,v=rows0[j]
        sep=max(0,abs(u-x)-2*delta-F(rounding,10))
        q=(abs(y-v)+rounding*(margin(i)+margin(j))-L*sep)/2
        cases.append((max(F(0),q),i,j))
    return max(cases)
def build(L,optimistic=False,delta=0):
    err,_,_=error(rows0,L,delta,-int(optimistic))
    p={};results=[]
    for i in sorted(rows0,key=rows0.get):
        x,y=rows0[i];z=x
        if optimistic:
            z=x-F(1,20)
            if L>0:
                for j,u in p.items():
                    z=max(z,u+(abs(y-rows0[j][1])-margin(i)-margin(j)-2*err)/L)
            assert z<=x+F(1,20)
        p[i]=z
    for i,(x,y) in rows0.items():
        for t in sorted(set([p[i]-delta,p[i]+delta])):
            b=max(v-err-optimistic*margin(j)-L*max(F(0),abs(t-p[j])-delta)for j,(_,v)in rows0.items())
            assert abs(b-y)<=err+optimistic*margin(i)
            results.append([L,'best_print'if optimistic else 'fixed',delta,i,t,b,err])
    return results
if __name__=='__main__':
    z=[x-y for x,y in rows0.values()]
    write('pairs','id signal binding difference absolute',[[i,*map(float,(x,y,x-y,abs(x-y)))]for i,(x,y)in rows0.items()])
    write('summary','n S_higher mean_gap median_gap MAE max_abs',[[len(z),sum(v>0 for v in z),float(sum(z)/len(z)),float(median(z)),float(sum(map(abs,z))/len(z)),float(max(map(abs,z)))]])
    core=[];drop=[];certs=[]
    for L in (0,1,2,5,10):
        gaps=[error(rows0,L,rounding=r)for r in (-1,0,1)]
        certs+=build(L,True)
        for d in [F(0),F(1,10),F(1,5),F(1)]:
            certs+=build(L,False,d)
            loss,i,j=error(rows0,L,d)
            core.append([L,float(d),float(loss),i,j,float(gaps[0][0]),float(gaps[2][0])])
        for n in [1,2]:
            for rem in combinations(rows0,n):
                q,i,j=error([k for k in rows0 if k not in rem],L)
                drop.append([L,n,'+'.join(rem),float(q),i,j])
    write('calibration','slope radius minimax i j best_print_zero_radius worst_print_zero_radius',core)
    write('omissions','slope removed omit minimax i j',drop)
    write('fits','slope input radius id input_exact value_exact maxerr_exact',certs)
    target=[]
    for err in [5,10,15,20]:
        L,i,j=max(((abs(y-v)-2*err)/abs(x-u),i,j)for (i,(x,y)),(j,(u,v)) in combinations(rows0.items(),2))
        assert error(rows0,L)[0]==err
        target.append([err,float(L),i,j])
    write('targets','maxerr min_slope i j',target)
    ew=rows('ewert')
    assert set(r['signal_gt']for r in ew)=={80}
    write('censored','model low high best_constant minimax',[[k,i,j,(i+j)/2,(j-i)/2]for k,i,j in [('centres',min(r['activity']for r in ew),max(r['activity']for r in ew)),('ranges',min(r['activity']-r['plusminus']for r in ew),max(r['activity']+r['plusminus']for r in ew))]])
    print('Table constraints checked')
