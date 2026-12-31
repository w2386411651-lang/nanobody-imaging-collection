"""All 6 panel comparisons, signal control and sensitivity to support."""
from base import *
groups={}
for row in inp('source/cao'):
    d=groups.setdefault(row['panel'],{})
    i=int(row['layer']);assert i not in d
    d[i]=F(row['value'])/(1000 if row['unit']=='nM'else 1)
stats=inp('source/cao_stats')
for c,a in groups.items():
    for m,z in zip([avg(a.values()),pop(a.values())],[s for s in stats if s['panel']==c],strict=True):
        assertclose(m*(1000 if c[-1]=='c'else 1),z['cache'])
def comp(a,b):
    pair=[(i,j) for i in a for j in b]
    return [avg(a),avg(b),avg(a)/avg(b),g(a)/g(b),min(i/j for i,j in pair),max(i/j for i,j in pair)]
out=[]
for c,d in combinations(groups,2):
    a,b=groups[c],groups[d];common=sorted(a.keys()&b.keys())
    u,v=[[j[k]for k in common]for j in [a,b]]
    r=[i/j for i,j in zip(u,v)]
    out.append([c,d,'|'.join(map(str,common)),*map(n,comp(a.values(),b.values())+comp(u,v)+[min(r),max(r)]),
                int((avg(a.values())-avg(b.values()))*(avg(u)-avg(v))<0)])
assert len(out)==6 and [z[:2]for z in out if z[-1]]==[['4d','4e']]
put('cao_pairs','left right shared all_L all_R all_Rratio all_Gratio all_free_lo all_free_hi match_L match_R match_Rratio match_Gratio match_free_lo match_free_hi common_lo common_hi reversal',out)
a,b=groups['4d'],groups['4e']
l,m,h=[a[i]for i in (1,2,3)];r,s,t=[b[i]for i in (2,3,4)]
assert l<r<m<s<h<t
assert min(v-u for u,v in zip(sorted(a.values()),sorted(b.values())))==F(3,10)
assert min(m-r,h-s)==F(2,5)
out=[];curve=[]
for e in [F(0),F(1,20),F(1,10)]:
    w=(m-r+h-s)/2
    def cross(err):
        x=math.log((m-err)*(h-err)/((r+err)*(s+err)))/2
        return x/(x-math.log((l-err)/(t+err)))
    u=(h-e)/(s+e)
    # p and q are masses at the lower common layer
    out.append([*map(n,[e,(w-2*e)/(w+t-l),(w+2*e)/(w+t-l),cross(e),cross(-e),
               (h-s-2*e)/(h-m),math.log(u)/math.log((h-e)/(m-e)),
               (h-s-2*e)/(h-s+t-l),math.log(u)/math.log(u*(t+e)/(l-e)),
               (l+m+2*h-2*r-s-t)/4-2*e,((l-e)*(m-e)*(h-e)**2/((r+e)**2*(s+e)*(t+e)))**.25,w-2*e])])
    for j in [F(i,100)for i in range(101)]+[F(1,3),F(3,17)]:
        R=w*(1-j)+(l-t)*j
        def gr(err):return float((m-err)*(h-err)/((r+err)*(s+err)))**((1-float(j))/2)*float((l-err)/(t+err))**float(j)
        curve.append(list(map(n,[e,j,R,R-2*e,R+2*e,gr(0),gr(e),gr(-e)])))
put('sharp','delta Rfirst Rlast Gfirst Glast Rtv2 Gtv2 Rtv4 Gtv4 union_Rdiff_lower union_Gratio_lower union_median_diff_lower',out)
put('curve','delta extra_mass Rdiff Rlow Rhigh Gratio Glow Ghigh',curve)
sig={}
for z in inp('source/signal'):
    sig.setdefault(z['panel'],{})[int(z['layer'])]=[F(z[k])for k in 'uvw']
A,B=sig.values()
out=[]
for i in sorted(A.keys()&B.keys()):
    pairs=[x-y for x,y in product(A[i],B[i])]
    out.append([i,*map(n,[avg(A[i]),avg(B[i]),avg(pairs)]),sum(v>0 for v in pairs),sum(v==0 for v in pairs),sum(v<0 for v in pairs)])
put('signal','layer mean_U mean_V difference greater same lower',out)
print('Signal all and shared:',avg(map(avg,A.values()))-avg(map(avg,B.values())),avg(avg(A[i])-avg(B[i])for i in B))

# A descriptive count only. No pairing inferred, no claim of independence.
diff=Counter({0:1})
for k in sorted(B):
    assert all(z.denominator==1 for z in A[k]+B[k])
    new=Counter()
    for s,n0 in diff.items():
        for u,v in product(A[k],B[k]):new[s+int(u-v)]+=n0
    diff=new
assert sum(diff.values())==9**6
u=avg(avg(A[k])for k in B);v=avg(map(avg,B.values()));extra=avg(A[7])
assert F(sum(k*z for k,z in diff.items()),9**6*6)==u-v
print('Signal U,V,extra,tie',u,v,extra,(v-u)/(extra-u))
print(min(diff),max(diff),[sum(z for k,z in diff.items()if (k>0)-(k<0)==j)for j in (-1,0,1)])
put('signal_counts','sum difference selections',[[j,n(F(j,6)),diff[j]]for j in sorted(diff)])
