"""Preservation of identity over common-shift disks."""
from analysis import *
from opt import solve as o
from math import isqrt
S=o.S
steps=(0,.25,.5,1,2,3,4,5)
def allsets(E,span,h,best,t):
    U={frozenset(o.hits(E,*t,h*h)):t};assert len(next(iter(U)))==best
    todo=[(E,0,0,span)];unresolved=nodes=0
    while todo:
        G,x,y,r=todo.pop();nodes+=1
        if r<=1 or nodes>150000:
            unresolved+=1;continue
        for _,a,b,s in o.children(x,y,r):
            L=[]
            for e in G:
                if any(max(abs(a-u)-s,0)**2+max(abs(b-v)-s,0)**2>=h*h for u,v in e[1:3]):continue
                if any(p*a+q*b-z>=w*s for p,q,z,w in e[3]):continue
                L.append(e)
            if len(L)<best:continue
            if len(L)==best and frozenset(e[0]for e in L)in U:continue
            W=frozenset(o.hits(L,a,b,h*h))
            assert len(W)<=best
            if len(W)==best:U.setdefault(W,(a,b))
            if len(L)>best or len(W)<best:todo.append((L,a,b,s))
    return U,unresolved,nodes
def erode(E,h,r):
    return [(i,c,d,tuple((p,q,k-isqrt(r*r*(p*p+q*q)),w)for p,q,k,w in V))
            for i,c,d,V in E if o.d2(c,d)<4*(h-r)**2]
def direct(E,h,t):
    x,y=t
    for i,c,d,V in E:
        l=min(h-hypot(x-c[0],y-c[1]),h-hypot(x-d[0],y-d[1]))
        if l<=0:continue
        for p,q,k,w in V:
            if w:l=min(l,(k-p*x-q*y)/hypot(p,q))
            else:l=-inf
        if l>0:yield i,l/S
def run():
    z=[];ident=[];eq=[];allid=[];clear=[]
    data=o.load()
    for gate in (10,5,20):
        h=gate*S;E,span=o.events(data,h);ref=read('opt/result'+str(gate))[0]
        t=(int(ref['tx_integer']),int(ref['ty_integer']));best=int(ref['best'])
        U,err,nodes=allsets(E,span,h,best,t)
        W0=set.intersection(*map(set,U));W1=set.union(*map(set,U))
        eq.append([gate,best,len(U),len(W0),len(W1),err,nodes])
        for j,(V,T)in enumerate(U.items()):
            assert o.ref(data,T,h)==V
            for i in sorted(V):allid.append([gate,j,*T,*i])
        print('set counts',eq[-1],flush=True)
        for name,T in [('zero',(0,0)),('nominal',t)]:
            for i,c in direct(E,h,T):clear.append((gate,name,*i,c))
        for delta in steps:
            r=int(delta*S)
            F=erode(E,h,r)
            k=h-r
            zero=o.hits(F,0,0,k*k);nom=o.hits(F,*t,k*k)
            if r:T,b,leaves=o.solve(F,span,k)
            else:T,b,leaves=t,best,[('',best)]
            opt=o.hits(F,*T,k*k)
            for P,J in [((0,0),zero),(t,nom),(T,opt)]:
                assert J=={i for i,d in direct(E,h,P)if d>delta}
            assert b==len(opt) and max(len(zero),len(nom))<=b
            upper=max(v for _,v in leaves)
            assert upper>=b
            z.append((gate,delta,len(zero),len(nom),b,upper,*T,T[0]/S,T[1]/S,len(o.hits(E,*T,h*h)),len(opt&zero),len(opt&nom)))
            for i in sorted(opt):ident.append((gate,delta,*i))
            print(z[-1][:6],flush=True)
    write('maximum_sets','gate best distinct intersection union unresolved nodes',eq)
    write('maxima','gate solution x_integer y_integer group a b u v',allid)
    write('guarantees','gate epsilon zero nominal robust upper tx_integer ty_integer tx_nm ty_nm instantaneous shared_zero shared_nominal',z)
    write('secure','gate epsilon group a b u v',ident)
    write('clearance','gate scheme group a b u v radius',clear)
if __name__=='__main__':run()
