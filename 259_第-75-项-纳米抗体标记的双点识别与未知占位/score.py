"""Finite comparison against cross-fitted nominal grid positions. Python standard library."""
from analysis import *
grid=nominal()
def inputs():
    U=defaultdict(list)
    for r in read('source/groups'):
        U[r['sample']].append((int(r['id']),int(r['fold'])))
    P=defaultdict(list)
    for v in read('source/detections'):
        P[v['sample'],int(v['id']),v['method'],v['mode']].append((float(v['x']),float(v['y'])))
    R={}
    for r in read('source/fits'):R[r['sample'],int(r['fold']),r['via']]=[float(r[k])for k in ['x','y','pca','angle']]
    return U,P,R
def project(p,g,use='input',dx=0,dy=0,da=0):
    x,y,pca,angle=g;t=radians((pca if use=='pca' else angle)+da);c=cos(t);s=sin(t)
    ans=[]
    for u,v in p:
        a,b=c*(u-x)+s*(v-y)-dx,c*(v-y)-s*(u-x)-dy
        d,j=min((hypot(a-m,b-n),j)for j,(m,n)in enumerate(grid))
        ans.append((j,d,a,b))
    return ans
def hits(z,h):
    q=[0]*12
    for j,d,*_ in z:
        if d<h:q[j]+=1
    return q
@lru_cache(None)
def absent(m,n,k):
    return F(comb(n-m,k),comb(n,k))
def retention(V,n,k):
    return [1-absent(c,n,k) for c in V]
def blocks(V,n,k):
    out=[0.,0.,0.,0.]
    for i in range(0,12,2):
        u,v=V[i:i+2]
        t=u+v
        p=comb(n-t,k-2)/comb(n,k) if k>=2 and t>=2 else 0.
        out[0]+=comb(t,2)*p
        out[1]+=u*v*p
        out[2]+=float(1-absent(u,n,k)-absent(v,n,k)+absent(t,n,k))
        out[3]+=min(u,1)*min(v,1)
    return out
def audit(S,mode,via,h,dx=0,dy=0,da=0):
    U,P,R=S
    for key in batches:
        W=[]
        for t,f in U[key]:
            g=R[key,f,'output'if via=='output'else'input']
            z=[project(P[key,t,a,mode],g,via,dx,dy,da)for a in algs]
            n,m=map(len,z);k=min(n,m)
            c,d=[hits(v,h)for v in z];a,b=[sum(t>0 for t in v)for v in (c,d)]
            x,y=retention(c,n,k),retention(d,m,k)
            na,nb=sum(x),sum(y)
            W.append((t,n,m,k,c,d,a,b,x,y,na,nb,z))
        yield key,W
def core(W):
    N=len(W);A=sum(q[1]for q in W);B=sum(q[2]for q in W)
    a=sum(q[6]for q in W);b=sum(q[7]for q in W);k=sum(q[3]for q in W)
    x,y=[float(sum(q[j]for q in W))for j in (10,11)]
    return N,A,B,k,a,b,x,y,(B-A)/N,(b-a)/N,(y-x)/N,(2*(b-a)-(B-A))/N
def main():
    S=inputs();stats=[];pairs=[];geo=[];aligned=[];obj=[];fixed=[];both=[];blocksout=[];support=[]
    modes=[('filtered','input',h)for h in [2,3,4,5]]+[('filtered',u,5)for u in ['pca','output']]+[('earlier','input',5)]
    for mode,via,h in modes:
        for key,W in audit(S,mode,via,h):
            N,A,B,k,a,b,x,y,dc,dh,de,dl=core(W)
            stats.append([key,mode,via,h,*core(W),a/(12*N+A-a),b/(12*N+B-b)])
            if via!='input' or mode!='filtered':continue
            for j,name in enumerate(algs):
                n,H,T=(A,a,x)if not j else (B,b,y)
                loose=sum(sum(r[4+j])for r in W)
                vet=[d for r in W for t,d,u,v in r[-1][j]if d<h]
                geo.append([key,h,name,N,n,H,n-H,12*N-H,H/n,H/(12*N),H/(12*N+n-H),loose,loose-H,n-loose,n+12*N-2*H,k,T])
                zz=[(blocks(q[4+j],q[1+j],q[1+j]),blocks(q[4+j],q[1+j],q[3]))for q in W]
                blocksout.append([key,h,name,6*N,*[fsum(q[w][p]for q in zz)for w in [0,1]for p in range(3)]])
            X=[q for q in W if q[1]==q[2]]
            fixed.append([key,h,len(X),sum(q[1]for q in X),sum(q[6]for q in X),sum(q[7]for q in X),sum(q[7]>q[6] for q in X),sum(q[7]<q[6] for q in X)])
            if h!=5:continue
            for t,u,v,m,c,d,l,r,p,q,a1,b1,z in W:
                obj.append([key,t,u,v,m,l,r,float(a1),float(b1),2*(r-l)-(v-u),int(bool(u and v)),*c,*d])
                for j,Y in enumerate(z):
                    for ix,(site,dist,sx,sy)in enumerate(Y,1):aligned.append([key,t,algs[j],ix,site,dist,sx,sy,int(dist<5)])
            for name,fun in [('outputs',lambda q:q[2]-q[1]),('hits',lambda q:q[7]-q[6]),('even',lambda q:q[11]-q[10]),('loss_gain',lambda q:2*(q[7]-q[6])-q[2]+q[1])]:
                v=[fun(q) for q in W]
                pairs.append([key,name,N,sum(x>0 for x in v),sum(x==0 for x in v),sum(x<0 for x in v),float(avg(v)),float(median(v))])
            for label,V in [('all',W),('both',[q for q in W if q[1] and q[2]]),('common_zero',[q for q in W if q[1] or q[2]])]:
                both.append([key,label,*core(V)])
    head='N A B k H_A H_B E_A E_B point_gain hit_gain even_gain loss_gain'
    write('scores','sample mode fit radius '+head+' J_A J_B',stats)
    write('cases','sample id n_A n_B k H_A H_B E_A E_B loss_gain both '+' '.join(a+str(j)for a in ['A','B']for j in range(12)),obj)
    write('geometry','sample radius method N points hits surplus vacant hits_per_point coverage jaccard near duplicate outside loss k retained_hits',geo)
    write('aligned','sample id method order site distance u v matched',aligned)
    write('paired','sample quantity N positive tied negative mean median',pairs)
    write('equal','sample radius N points H_A H_B higher lower',fixed)
    write('selection','sample set '+head,both)
    write('double','sample radius method blocks two distinct covered E_two E_distinct E_covered',blocksout)
if __name__=='__main__':main()
