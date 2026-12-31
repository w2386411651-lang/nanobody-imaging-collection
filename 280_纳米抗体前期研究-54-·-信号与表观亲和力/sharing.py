"""Shared KD across backgrounds and every subset; retain endpoint ties."""
from rounding import *

def matrix(n,order):
    a=[[0]*n for i in range(n)]
    for (i,j),x in zip(combinations(range(n),2),order):
        a[i][j]=x;a[j][i]=-x
    return a
def completion(A,s,t):
    n=len(A);mat=matrix(len(s),t)
    b=[i for i in range(n)if i not in s]
    fixed=sum(1+A[s[i]][s[j]]*mat[i][j]for i,j in combinations(range(len(s)),2))
    # Strictly refine ties of the missing signal without changing either extreme.
    # Known signal ties, if present, remain tied.
    blocks=sorted(set(sum(q>0 for q in row)for row in mat))
    k=[sum(q>0 for q in row)for row in mat]
    scores=[[sum(1+(1 if rank<gap else -1)*A[v][j]for j,rank in zip(s,k))
             for gap in blocks+[len(s)]]for v in b]
    lo=fixed+sum(map(min,scores))+sum(not A[i][j]for i,j in combinations(b,2))
    hi=fixed+sum(map(max,scores))+sum(1+abs(A[i][j])for i,j in combinations(b,2))
    return lo,hi
def run():
    report=[]
    for method in ('standard','standard_only','merged','merged_alt'):
        z=rows(method);n=len(z);s=[i for i,v in enumerate(z)if v[2]!=None]
        m=len(s);g=[z[i]for i in s]
        R=weak(z,0);U=weak(z,1);V=weak(g,2)
        deltas=[];a1=[];a2=[]
        target=max(val(x,y)for x,y in product(weak(g,0),V))
        base=Q(next(v['subset_min']for v in get('rounding')if v['method']==method))*2
        obtained=False
        for r in R:
            A=matrix(n,r)
            fixed=tuple(A[i][j]for i,j in combinations(s,2))
            low=min(val(r,x)for x in U);high=max(val(r,x)for x in U)
            a1.extend([low,high])
            for y in V:
                lo,hi=completion(A,s,y)
                a2.extend([lo,hi]);deltas.extend([lo-high,hi-low])
            if obtained or max(val(fixed,y)for y in V)<target:continue
            # Only subsets with individual contributions low enough can attain the bound.
            cost=[[min(1+A[i][j]*sg for sg,ok in [
                (-1,x[1]-x[3]<y[1]+y[3]),(0,abs(x[1]-y[1])<=x[3]+y[3]),(1,x[1]+x[3]>y[1]-y[3])]if ok)
                for j,y in enumerate(z)]for i,x in enumerate(z)]
            def test(sel,j,v):
                if v>base:return False
                if len(sel)==m:
                    part=tuple(A[i][l]for i,l in combinations(sel,2))
                    return any(val(part,q)==base for q in weak([z[i]for i in sel],1))
                return any(test(sel+[l],l+1,v+sum(cost[l][i]for i in sel))
                           for l in range(j,n-m+len(sel)+1))
            obtained=test([],0,0)
        row=[method,len(R),len(U),len(V),half(min(a1)),half(max(a1)),half(min(a2)),half(max(a2)),half(min(deltas)),half(max(deltas)),half(base),half(target),int(obtained)]
        print(*row,flush=True)
        report.append(row)
    put('sharing','method kd_orders first_orders second_recorded_orders first_min first_max second_min second_max second_minus_first_min second_minus_first_max first_subset_min second_observed_max attain_both',report)
if __name__=='__main__':run()
