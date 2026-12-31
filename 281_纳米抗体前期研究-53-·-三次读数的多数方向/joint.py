"""Certificates for simultaneous loss of strict majority. Integer enclosures, no floating tests."""
import csv, math, itertools
from fractions import Fraction as Q
from functools import lru_cache
from summarize import inp, put
from check_observed import worst5

# A parameter value is t = (2*k/n) - 1. Ranks start at one in the CSV files.
# Feasible assignments found by a discrete search. Only their verification needs to be repeated.
witness = {
 ('DC','all'):(140,[0,51,127,61,43,70,39,0,110,85,0,0,124,51,70,0,42,0,70,70]),
 ('DE','all'):(32,[11,11,0,0,0,19,32,0,23,16,16,0,0,16,16,16,16,16,16,16]),
 ('DC','adjacent'):(8,[2,0,7,0,0,4,3,0,7,3,0,0,8,3,4,0,0,5,4,4]),
 ('DE','adjacent'):(8,[2,2,0,8,4,0,7,0,6,4,4,0,0,4,4,4,4,4,4,4])}
S=10**26

def root(x):
    assert x>=0
    k=math.isqrt(x.numerator*S*S//x.denominator)
    return k,k+1

@lru_cache(None)
def point(mu,sd,t):
    """Enclose at scale S. z=sqrt(12-3t^2). Ordered readings = mu+sd*(-t-z,2t,-t+z)/(2*sqrt(3))."""
    assert -1<=t<=1 and sd>0
    a,b=root(t*t*sd*sd/3)
    if t<0:a,b=-b,-a
    l,h=root((4-t*t)*sd*sd)
    m=mu*S
    u=m.numerator//m.denominator
    return ((u+(-b-h)//2,u+1+(-a-l+1)//2),
            (u+a,u+1+b),
            (u+(l-b)//2,u+1+(h-a+1)//2))

def widen(v,r):
    return tuple((a-r,b+r)for a,b in v)

def can_fail(x,y):
    # Higher mean x. Two corresponding order statistics strictly higher imply >=5/9.
    return sum(a[0]>b[1] for a,b in zip(x,y))<2

def reverse(x,y):
    return sum(a[1]<b[0] for a,b in zip(x,y))>=2

def bins(group,n,r):
    # End coordinates are nonincreasing in t and the median is increasing.
    v=[point(*group,Q(2*j,n)-1)for j in range(n+1)]
    return [widen([(min(a[0],b[0]),max(a[1],b[1]))for a,b in zip(x,y)],r)
            for x,y in zip(v,v[1:])]

def supports(edges,boxes):
    pairs={}
    for a,b in edges:
        mask=[]
        for x in boxes[a]:
            mask.append(sum(1<<j for j,y in enumerate(boxes[b])if can_fail(x,y)))
        pairs[a,b]=mask
    return pairs

def at_vertex(edge,vertex,table):
    if edge[0]==vertex:
        return sum(1<<k for k,z in enumerate(table[edge]) if z)
    q=0
    for z in table[edge]:q|=z
    return q

def disjoint(table):
    # A matching on conflicting comparisons, not on materials.
    bad={}
    for e,f in itertools.combinations(table,2):
        for v in set(e).intersection(f):
            a=at_vertex(e,v,table);b=at_vertex(f,v,table)
            if a&b==0:bad[e,f]=(v,a,b)
    @lru_cache(None)
    def find(candidates):
        if not candidates:return ()
        e,f=candidates[0]
        incl=((e,f),)+find(tuple(z for z in candidates[1:]if e not in z and f not in z))
        omit=find(candidates[1:])
        return max((incl,omit),key=len)
    return [(e,f,*bad[e,f])for e,f in find(tuple(bad))]

def path_bound(count,table,n):
    best=[0]*n
    for i in range(1,count):
        masks=table.get((i,i-1),[0]*n)
        best=[max(j+int(mask>>k&1)for k,j in enumerate(best))for mask in masks]
    return max(best)

def separate_examples(edges,g,r):
    # A different certificate per edge, checked on an actual (not relaxed) grid point.
    n=140
    v=[[widen(point(mu,sd,Q(2*j,n)-1),r)for j in range(n+1)]for mu,sd in g]
    valid=[[j for j,row in enumerate(q)if row[0][0]>0]for q in v]
    for a,b in edges:
        pair=next(((x,y)for x in valid[a]for y in valid[b]if reverse(v[a][x],v[b][y])),None)
        assert pair is not None,(a,b)
        yield a+1,b+1,n,*pair
def main():
    result=[];conflict=[];examples=[];assign=[];grid=[]
    for p in ('DC','DE'):
        g=sorted((Q(t['mean']),Q(t['sd']))for t in inp('source/published')if t['id'].startswith(p))
        assert len(g)==20 and all(g[i][0]>g[i-1][0]for i in range(1,len(g)))
        for eps in [Q(0),Q(1,10**6)]:
            r=math.ceil(3*eps*S)
            assert min(x-y for (x,s),(y,z)in zip(g[1:],g))>2*eps and min(s for _,s in g)>eps
            allpairs=[(a,b)for a in range(len(g))for b in range(a)]
            possible=[(a,b) for a,b in allpairs if not worst5(g[a][0]-g[b][0]-2*eps,
                      (g[a][1]-eps,g[a][1]+eps),(g[b][1]-eps,g[b][1]+eps))]
            for v in separate_examples(possible,g,r):examples.append([p,str(eps),*v])
            left=[widen(point(*q,Q(0)),r)for q in g]
            assert all(x[0][0]>0 for x in left)
            assert not any(can_fail(left[a],left[b])for a,b in allpairs)
            for how in ('all','adjacent'):
                n=16
                edges=[e for e in possible if how=='all' or e[0]-e[1]==1]
                total=len(allpairs)if how=='all'else len(g)-1
                mat=supports(edges,[bins(y,n,r)for y in g])
                for (a,b),masks in mat.items():
                    grid.append((p,how,str(eps),a+1,b+1,n,' '.join(str(x)for x in masks)))
                matches=disjoint(mat)
                for e,f,v,ma,mb in matches:
                    conflict.append((p,how,str(eps),e[0]+1,e[1]+1,f[0]+1,f[1]+1,v+1,n,ma,mb))
                cap=len(edges)-len(matches)
                if how=='adjacent':cap=min(cap,path_bound(len(g),mat,n))
                k,pos=witness[p,how]
                vals=[widen(point(*y,Q(2*j,k)-1),r)for y,j in zip(g,pos,strict=True)]
                assert min(x[0][0] for x in vals)>0
                ok=[(a,b)for a,b in edges if reverse(vals[a],vals[b])]
                if eps==0:
                    for i,j in enumerate(pos):assign.append([p,how,i+1,k,j,str(Q(2*j,k)-1)])
                print(p,how,str(eps),len(edges),len(matches),len(ok),cap)
                assert len(ok)==cap
                if how=='all':
                    all_vals=vals
                # Verify the SAME positive all-pairs construction on BOTH objectives.
                reversed_direct=sum(sum(a[1]<b[0]for a in all_vals[i]for b in all_vals[j])>=5
                                     for i,j in allpairs if how=='all' or i==j+1)
                assert reversed_direct==cap
                assert all(sum(a[0]>b[1] for a in left[i] for b in left[j])>=5
                           for i,j in allpairs)
                result.append((p,how,str(eps),total,total-len(edges),len(edges),cap,
                    total-cap,total,total-len(edges)+len(matches),min(x[0][0] for x in vals)//(S//10**8)))
    put('joint','panel scope eps total guaranteed_by_pair undecided max_failed guaranteed_joint max_agree via_conflicts minimum_positive_times_1e8',result)
    put('conflicts','panel scope eps a b c d shared n support_ab support_cd',conflict)
    put('joint_witness','panel scope rank n index t',assign)
    put('separate','panel eps a b n index_a index_b',examples)
    put('support','panel scope eps a b n masks',grid)
if __name__=='__main__':main()
