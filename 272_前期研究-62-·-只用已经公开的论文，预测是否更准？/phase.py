from tight import *
def crossover(g,kind):
    R=10**8
    low=0;high=R
    l,pl=best(g,0,kind);h,ph=best(g,2,kind)
    assert l>0 and h<0
    path=ph if kind==min else pl
    while True:
        p=vals(g,path)
        while high>low+1:
            m=(low+high)//2;r=F(m,R)
            if middle(p,r,r)>0:low=m
            else:high=m
        test=F(low if kind==min else high,R)
        value,order=best({k:(middle(v,test,test),)for k,v in g.items()},0,kind)
        if (value>0 if kind==min else value<0): break
        if kind==min:low,high=0,low
        else:low,high=high,R
        path=order
    u=F(low,R);v=F(high,R)
    assert middle(p,u,u)>0>middle(p,v,v)
    if kind==min:
        assert l>0 and min(p[2],middle(p,v,1))<0 and middle(p,v,1)<0 and p[2]<0
        mid,_=best({k:(middle(w,0,u),)for k,w in g.items()},0,min)
        assert mid>0
    else:
        assert h<0 and middle(p,0,u)>0 and p[0]>0
        mid,_=best({k:(middle(w,v,1),)for k,w in g.items()},0,max)
        assert mid<0
    return dict(test=kind.__name__,lo=u*100,hi=v*100,verified=value,mid_check=mid,
          witness=' '.join(str(6+i)for i in path),coef0=p[0],coefmid=p[1],coef1=p[2])
def main():
    g=graph('missing')
    G=graph('missing',F(90));H=graph('missing',F(175,2))
    checks=[]
    for j in [0,2]:
        left={k:(4*H[k][j]-3*g[k][j]-G[k][j],3*G[k][j]+g[k][j]-4*H[k][j])for k in G}
        for i in [0,1]:
            q,_=best(left,i,min);high,_=best(left,i,max)
            checks.append(dict(u=j*50,v=85+5*i,min_d=q,max_d=high))
    print('derivatives',[float(r['min_d'])for r in checks],flush=True)
    save('derivatives',checks)
    out=[]
    for v,z in [(85,g),(90,G)]:
        for k in (min,max):
            r=crossover(z,k);out.append(dict(v=v,**r))
            print(v,r['test'],float(r['lo']),float(r['hi']),flush=True)
    save('phase',out)
if __name__=='__main__':main()
