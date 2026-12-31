"""Sharp missing-position envelopes, nominal grid only."""
from score import *
from bisect import bisect_left
def effects(H,points,available):
    # H is the vector of G5M minus GA per slot. A removal subtracts a difference.
    d=sum(H);b=len(H);m=available
    v=sorted(H,reverse=True)
    def first(x):
        if x<=0:return 0
        u=0
        for j,z in enumerate(v,1):
            if z<=0:return ''
            u+=z
            if u>=x:return j
        return ''
    low=d-sum(x for x in v[:m]if x>0);high=d-sum(x for x in v[b-m:]if x<0)
    return [float(d),float(low),float(high),float(d-sum(v[:m])),float(d-sum(v[b-m:])),first(d),first(d-F(points,2))]
def dist_w(V,z,k,even):
    n=len(z);S=[[]for _ in grid]
    for j,d,*_ in z:
        if d<5:S[j].append(1-d/5)
    if not even:return [max(v,default=0)for v in S]
    return [sum(s*float(absent(i,n,k)-absent(i+1,n,k))for i,s in enumerate(sorted(v,reverse=True)))for v in S]
def main():
    S=inputs();rows=[];whole=[];curve=[];witness=[];more=[];den=[]
    for h in (2,3,4,5):
        for s,W in audit(S,'filtered','input',h):
            N,A,B,k,a,b,x,y,*_=core(W);L=12*N;m=L*6//100
            raw=[];even=[];labels=[];over=0;only=[];q=[];u=[];v=[];e=[]
            for i,n,t,k,c,d,l,r,pa,pb,m1,m2,z in W:
                R=[int(w>0)-int(v>0)for v,w in zip(c,d)]
                V=[bb-aa for aa,bb in zip(pa,pb)]
                raw.extend(R);even.extend(V)
                only.append(max(R));q.append(min(R));u.append(max(V));v.append(min(V))
                over+=sum(x>0 and y>0 for x,y in zip(c,d))
                labels.extend((i,j)for j in range(12))
            for mode,vec,delta,hi,lo in [('raw',raw,B-A,only,q),('equalized',even,0,u,v)]:
                base,low,high,elo,ehi,first,t0=effects(vec,delta,m)
                worst1=base-sum(max(0,o)for o in hi);best1=base-sum(min(0,o)for o in lo)
                rows.append([s,h,mode,N,L,m,delta,base/N,low/N,high/N,elo/N,ehi/N,first,t0,(2*base-delta)/N,(2*low-delta)/N,(2*high-delta)/N,float(worst1/N),float(best1/N),.94*base/N,(1.88*base-delta)/N])
                if h==5:
                    for direction,sgn in [('min',1),('max',-1)]:
                        take=sorted(zip(vec,labels),key=lambda r:-sgn*r[0])
                        for pos,(w,(i,t))in enumerate(take[:m],1):
                            witness.append([s,mode,direction,pos,i,t,float(w),int(sgn*w>0)])
                    sv=sorted(vec)
                    for tenth in range(101):
                        t=tenth*L//1000
                        curve.append([s,mode,tenth/10,t,(base-float(sum(w for w in sv[L-t:]if w>0)))/N,(base-float(sum(w for w in sv[:t]if w<0)))/N])
            den.append([s,h,L,a-over,b-over,over,L-a-b+over])
            if h==5:
                for mode in ['raw','equalized','equal_points']:
                    V=[r for r in W if mode!='equal_points'or r[1]==r[2]]
                    vals=[[],[]];vec=[]
                    for i,n,t,k,c,d,l,r,pa,pb,m1,m2,z in V:
                        va,vb=[dist_w(w,Z,k,mode=='equalized') for w,Z in zip([c,d],z)]
                        vals[0].extend(va);vals[1].extend(vb);vec.extend(q-p for p,q in zip(va,vb))
                    L1=len(vec);N1=len(V);budget=L1*6//100
                    base,low,high,*_=effects(vec,0,budget)
                    whole.append([s,mode,N1,sum(vals[0])/N1,sum(vals[1])/N1,base/N1,low/N1,high/N1])
    write('missing','sample radius type N slots budget surplus_points gain lower upper exact_lower exact_upper first_tie first_loss_tie loss_gain loss_lower loss_upper one_lower one_upper common6 common6_loss',rows)
    write('statuses','sample radius slots only_A only_B both neither',den)
    write('missing_curve','sample type pct sites lower upper',curve)
    write('missing_examples','sample type direction rank id site removed_difference use_if_at_most',witness)
    write('integrals','sample type N A B diff lower upper',whole)
if __name__=='__main__':main()
