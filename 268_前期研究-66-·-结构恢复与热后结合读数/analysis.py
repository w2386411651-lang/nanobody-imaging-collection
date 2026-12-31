from public import *
splits={'AB':(A,B),'BA':(B,A),'no_ref':(A[1:],B),'BA_no_ref':(B,A[1:]),'BA_ref':(B+A[:1],A[1:])}
def main():
    outcomes=[];ranges=[];evidence=[];stars=[];perm=[]
    for name,(tr,te) in splits.items():
        y=[i.y for i in te]
        for cap in [100,120,math.inf]:
            for k in methods:
                p=pred(tr,te,k,cap)
                if all(math.isfinite(x) for x in p):
                    group=st.fmean(p)
                    outcomes.append([name,cap,k,*scores(p,y),group,mae([group]*len(p),y)])
                if name=='AB' and cap==100:
                    for idx,v in enumerate(it.permutations(p),1):
                        d=scores(v,y)
                        perm.append([k,idx,*d])
                if k not in M:continue
                v=envelope(tr,te,k,cap)
                e=error(tr,k);g=error(tr+te,k)
                wt=st.fmean(u-l for l,u in v)
                for item,(l,u) in zip(te,v):
                    evidence.append([name,cap,k,item.key,l,u,(l+u)/2,item.y])
                if all(math.isfinite(u) for l,u in v):
                    low,high=extremes(te,k,v)
                    for sign,(score,f) in zip(['min','max'],[low,high]):
                        for q,h in zip(te,f):stars.append([name,cap,k,sign,q.key,h,abs(q.y-h)])
                    lo,hi=low[0],high[0]
                else:lo=hi=''
                ranges.append([name,cap,k,e,g,g-e,wt,lo,hi])
    save('test','split cap method mae worst rmse bias agree disagree ties avg_prediction mae_flat',outcomes)
    save('envelopes','split cap method id lower upper middle observed',evidence)
    save('optimal','split cap method radius joint extra width best_mae worst_mae',ranges)
    save('witness','split cap method which id point error',stars)
    save('permutations','method arrangement mae worst rmse bias agree disagree ties',perm)
    ordinal=[]
    for k in M:
        v=envelope(A,B,k)
        for order in it.permutations(range(4)):
            # In ascending predicted order. Check only feasibility and ordinal agreement.
            if any(le(B[j],B[i],k) for i,j in it.combinations(order,2)):continue
            q=[B[i]for i in order]
            u=[v[i]for i in order]
            d=min((u[j][1]-u[i][0])/(j-i)for i,j in it.combinations(range(4),2))
            if d<=0:continue
            f=[r._replace(t=i)for i,r in enumerate(q)]
            g,h=extremes(f,'T',u)
            concord=sum(i.y<j.y for i,j in it.combinations(q,2))
            ordinal.append([k,concord,6-concord,d,g[0],h[0]])
    save('orders','method agree disagree max_separation mae_inf mae_sup',ordinal)
    print(len(outcomes),'comparisons;',len(stars),'joint extrema coordinates;',len(ordinal),'strict total orders.')
if __name__=='__main__':main()
