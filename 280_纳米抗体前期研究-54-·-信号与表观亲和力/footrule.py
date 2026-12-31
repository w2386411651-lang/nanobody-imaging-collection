"""Indirect concordance bounds via Spearman's footrule (not a call to an R package)."""
from context_shift import *
def foot(n,P):
    missing=sorted(set(range(n)).difference(P))
    def extremum(U,func):
        f={(0,0):0}
        for i in range(len(P)+1):
            for j in range(len(U)+1):
                c=i+j-1
                if i+j:
                    options=[]
                    if i:options.append(f[i-1,j]+abs(P[i-1]-c))
                    if j:options.append(f[i,j-1]+abs(U[j-1]-c))
                    f[i,j]=func(options)
        return f[len(P),len(U)]
    return extremum(missing,min),extremum(missing[::-1],max)
def run():
    data=[]
    for ref in get('context'):
        me=ref['method'];g=sorted(rows(me));n=len(g);m=math.comb(n,2)
        P=[i for v,i in sorted((z[2],i)for i,z in enumerate(g) if z[2]is not None)]
        f,h=foot(n,P);q,v=foot(n,P[::-1])
        # K <= F <= 2K for the inversion count K; if K > 0 then K <= F-1.
        baseline=(max(0,m-h),m-f//2)
        known=int(ref['matched_second']);mx=known+int(ref['missing_pairs'])
        low=max(known,m-h+1,q//2)
        high=min(mx,v-1,m-f//2)
        direct=(int(ref['second_min']),int(ref['second_max']))
        assert baseline[0]<=low<=direct[0]<=direct[1]<=high<=baseline[1]
        data.append([me,n,f,h,q,v,*baseline,low,high,*direct])
    put('footrule','method n F_min F_max reverse_F_min reverse_F_max indirect_min indirect_max strengthened_min strengthened_max direct_min direct_max',data)
    for v in data:print(*v)
if __name__=='__main__':run()
