"""Coordinates are numerical excerpts. Exact 2D nearest points and maximum matching with dual certificates."""
from analysis import *
from math import floor,inf
from collections import deque
def grid(points):
    g=defaultdict(list)
    for i,(x,y) in enumerate(points):g[floor(x),floor(y)].append((i,x,y))
    return g
def near(x,y,g):
    a,b=floor(x),floor(y)
    result=(inf,None); d=0
    while True:
        if d>2000:raise ValueError()
        for e in range(a-d,a+d+1):
            for f in range(b-d,b+d+1):
                if d and max(abs(a-e),abs(b-f))!=d:continue
                for j,u,v in g.get((e,f),()):
                    result=min(result,((x-u)**2+(y-v)**2,j))
        limit=min(x-a+d,a+1+d-x,y-b+d,b+1+d-y)
        if result[0]<limit**2:return 130*sqrt(result[0]),result[1]
        d+=1
def graph(A,g):
    ans=[]
    for x,y in A:
        a,b=floor(x),floor(y);row=[]
        for u in range(a-1,a+2):
            for v in range(b-1,b+2):
                for j,s,t in g.get((u,v),()):
                    z=130*sqrt((x-s)**2+(y-t)**2)
                    if z<=40:row.append((j,z))
        ans.append(row)
    return ans
def match(L):
    owner={}
    def add(i,seen):
        for j in L[i]:
            if j in seen:continue
            seen.add(j)
            if j not in owner or add(owner[j],seen):
                owner[j]=i;return True
        return False
    for i in range(len(L)):add(i,set())
    left=set(range(len(L)))-set(owner.values());q=deque(left);right=set()
    while q:
        u=q.popleft()
        for j in L[u]:
            if j in right:continue
            right.add(j)
            i=owner[j]
            if i not in left:q.append(i);left.add(i)
    cover=set(range(len(L)))-left
    assert all(i in cover or j in right for i,T in enumerate(L)for j in T)
    assert len(set(owner.values()))==len(owner)==len(right)+len(cover)
    assert all(j in L[i] for j,i in owner.items())
    return owner,cover,right
def main():
    pts=defaultdict(list);orig=defaultdict(list)
    for r in read('source/points'):
        i=int(r['cloud'])
        pts[i].append((float(r['x']),float(r['y'])))
        if r['list']:orig[i].append(float(r['distance_nm']))
    tests=[];effects=[];proof=[]
    for i,js in [(107,[129,136]),(163,[186,193,200]),(162,[186,193,200])]:
        for j in js:
            for u,v in [(i,j),(j,i)]:
                if not orig[u]:continue
                g=grid(pts[v])
                z=[near(x,y,g) for x,y in pts[u]]
                err=[abs(a-b) for (a,_),b in zip(z,orig[u],strict=True)]
                tests.append([u,v,u+6,len(z),sum(e<=1e-7 for e in err),max(err),sum(a<=20 for a,_ in z),sum(a<=20 for a in orig[u])])
                if u==i:fwd=z
                else:back=z
            if i==162:continue
            rows=graph(pts[i],grid(pts[j]))
            for h in (5,10,15,20,30,40):
                L=[[b for b,z in row if z<=h]for row in rows]
                owner,A,B=match(L)
                R=sum(a<=h for a,b in fwd);T=sum(a<=h for a,b in back)
                mutual=sum(a<=h and back[b][1]==k for k,(a,b) in enumerate(fwd))
                assert sum(bool(t) for t in L)==R and len({b for t in L for b in t})==T
                assert mutual<=len(owner)<=min(R,T)
                effects.append([i,j,h,len(fwd),len(back),R,T,sum(map(len,L)),mutual,len(owner),len(A),len(B),R-len(owner),100*R/len(fwd),100*len(owner)/len(fwd)])
                if h==20:
                    for b,a in sorted(owner.items()):
                        assert (a in A)!=(b in B)
                        proof.append([i,j,a+1,b+1,'left' if a in A else 'right'])
    write('distances','from to file n equal max_abs_nm near20 archived20',tests)
    write('matching','left right nm n_left n_right left_near right_near edges mutual maximum cover_left cover_right left_unavoidable any_pct unique_pct',effects)
    write('certificate','left right row_left row_right cover',proof)
if __name__=='__main__':main()
