from analysis import *
E={g:[tuple(float(v[f'c{j}'])for j in range(1,19)if v[f'c{j}']!='')for v in read('source/external')if v['group']==g] for g in ('D1','D2','D3','D4','L9')}
def moment(v):
    n=len(v);s=stdev(v);m=abs(avg(v))
    return max(n*m,sqrt(max(0,2*(n-1)*s*s-n*(n-2)*m*m))),max((2*k-n)*m+2*sqrt(k*(n-k)*(n-1)/n)*s for k in range(n+1))
def vector(g,base='mean',h=0,last=None,width=None):
    x=E[g];step=5 if g=='L9'else 8
    c=list(map(avg,zip(*x[(last or len(x))-(width or step):last or len(x)])))
    b=list(map(avg,zip(*x[:step])))if base=='mean'else list(x[0])if base=='first'else [1.]*len(c)
    return [(100*(a/b0-1),100*(z/b0-1))for a,z,b0 in zip(x[step+h],c,b)]
def comp(z):
    u=sum(abs(a)for a,b in z);w=sum(abs(b)for a,b in z);v=sum(abs(a-b)for a,b in z)
    h,c=zip(*z);r=avg(h);s=avg(c)
    G=100*(1-abs(s/r));J=100*(1-w/u)
    a,b=moment(h);p,q=moment(c)
    assert a>0 and (1-q/a)*100-1e-6<=J<=(1-p/b)*100+1e-6
    return [len(z),r+100,stdev(h),100+s,stdev(c),G,J,G-J,50*(u+v-w)/u,100*(1-q/a),100*(1-p/b),*[x for e in [2,5,10] for x in (sum(abs(t)>e for t in h),sum(abs(t)>e and abs(k)<=e for t,k in z))]]
def rows():
    for g in E:
        step=5 if g=='L9'else 8
        if g!='L9':
            sec=[float(r['time'])for r in read('source/external')if r['group']==g]
            assert sec[79]<=20<sec[80]
            yield g,'visible','mean',9,80,8,0,vector(g,last=80)
        for base,h in product(['mean','first','as_printed'],range(2)):
            for width in sorted(set([1,5,step,15,25])):
                desc='main'if (base,h,width)==('mean',0,step)else 'alternative'
                yield g,desc,base,h+step+1,len(E[g]),width,0,vector(g,base,h,None,width)
        for t in range(len(E[g])*3//4+1,len(E[g])+1):
            yield g,'late','mean',step+1,t,1,0,vector(g,'mean',0,t,1)
        z=vector(g)
        for i in range(len(z)):
            yield g,'omit','mean',step+1,len(E[g]),step,i+1,z[:i]+z[i+1:]
if __name__=='__main__':
    tab=[];units=[];rob=[];trace=[]
    for g,desc,b,h,j,w,drop,z in rows():
        tab.append([g,desc,b,h,j,w,drop,*comp(z)])
        if desc=='main':
            units.extend([g,k+1,a+100,c+100,abs(a),abs(c)]for k,(a,c)in enumerate(z))
    for g in E:
        for test in ['alternative','late','omit']:
            aset=[r[14]for r in tab if r[0]==g and r[1]==test]
            rob.append([g,test,len(aset),min(aset),median(aset),max(aset),sum(t>=20 for t in aset)])
        for i,x in enumerate(E[g]):trace.append([g,i+1,avg(x),stdev(x)])
    write('external_results','group test baseline H end width omit n H_mean H_sd C_mean C_sd G E gap retraced E_min E_max out2 back2 out5 back5 out10 back10',tab)
    write('external_units','group unit H C abs_H abs_C',units)
    write('external_sensitivity','group test total min median max at_least_20',rob)
    write('external_traces','group obs source_mean source_sd',trace)
    print('Independent data',len(tab),len(units))
