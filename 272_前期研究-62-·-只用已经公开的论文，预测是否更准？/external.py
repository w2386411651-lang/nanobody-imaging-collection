from common import *
def change(X,u):
    return [replace(p,y=F(u))if p.id=='P15'else p for p in X]
def white():
    out=[]
    for key in ['past','loo','gate','half']:
        def fn(h):
            X=change(MAIN,85+5*h)
            z=loo(X,targets={p.id for p in MAIN[5:]}) if key=='loo' else roll(X)
            return avg((t.e-(0 if key=='gate'and not t.inside else F(1,2)if key=='half'else 1)*t.h)**2-t.e**2 for t in z)
        v,w,c=fn(1),fn(-1),fn(0)
        a=(w+v)/2-c;b=(v-w)/2
        options=[0,1]
        if a and 0 < -b/(2*a)<1:options.append(-b/(2*a))
        assert fn(F(3,5))==a*F(9,25)+b*F(3,5)+c
        vals=[fn(t)for t in options]
        out.append(dict(rule=key,at85=c,at90=v,minimum=min(vals),maximum=max(vals),a=a,b=b,c=c))
    save('range2019',out)

def external():
    rows=[]
    W=ALL['W']
    for k,T,p in [('fixed15',MAIN,p)for p in PLUS]+[('rolling',past(p,MAIN+PLUS),p)for p in PLUS if len(past(p,MAIN+PLUS))>=5]:
        a=fold(p,T)
        rows.append(dict(test=k,id=p.id,training=len(T),all_earlier=int(all(t.first<p.first for t in T)),
            inside=int(a.inside),absolute0=abs(a.e),absolute1=abs(a.e-a.h),gain=abs(a.e)-abs(a.e-a.h),delta=a.diff))
    save('external',rows)
    bounds=[]
    def span(x):return [x-F(1,20),x+F(1,20)]
    for k,T in [('fixed15',MAIN),('rolling17',past(W,MAIN+PLUS))]:
        for mode in ('one','pp','relative'):
            def y(v,e): return v if mode=='one'else v-e/2 if mode=='pp'else v*(1+100/(100+e))/2
            ys=[y(v,e)for v,e in product(span(W.y),span(F('12.4')))]
            xs=[x if mode=='one'else x-q/2 for x,q in product(span(W.x),span(F('8.4')))]
            for s in ['raw','range']:
                pp=[];hh=[];bb=[]
                for z,x in product(([85,90]if s=='range'else[85]),[min(xs),max(xs)]):
                    a=fold(replace(W,x=x),change(T,z))
                    bb.append(a.base);pp.append(a.line);hh.append(a.h)
                # Both predictions stay below every possible observation.
                assert max(pp+bb)<min(ys)
                bounds.append(dict(train=k,W=mode,P15=s,Xlo=min(xs),Xhi=max(xs),Ylo=min(ys),Yhi=max(ys),
                        gain_min=min(hh),gain_max=max(hh),mae0_low=min(ys)-max(bb),mae0_high=max(ys)-min(bb),
                        mae1_low=min(ys)-max(pp),mae1_high=max(ys)-min(pp)))
    save('range2024',bounds)
if __name__=='__main__':white();external()
