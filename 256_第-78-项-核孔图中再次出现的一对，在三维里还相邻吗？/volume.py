"""Exploratory comparison with de novo within-side three-dimensional matching."""
from axial import *
from opt import solve as o
def pairsets(X,Z,scale,t):
    V={}
    for k in members:
        W=[]
        for g in groups:
            z=X[k][g];best={}
            for p,x in z.items():
                ds=sorted((abs(x-y)**2+scale**2*(Z[k,p]-Z[k,q])**2,q)for q,y in z.items()if p!=q)
                if ds and ds[0][0]<t*t and (len(ds)==1 or ds[0][0]<ds[1][0]):best[p]=ds[0][1]
            W.append({(a,b)for a,b in best.items()if a<b and best.get(b)==a})
        V[k]=W
    return V
def hits3(X,Y,g,Z,t,dz):
    D={(a,b):hypot(abs(x-y-t),Z[87,a]-Z[90,b]-dz)for a,x in X.items()for b,y in Y.items()}
    A={a:min(D[a,b]for b in Y)for a in X}
    B={b:min(D[a,b]for a in X)for b in Y}
    return {(a,b):d for (a,b),d in D.items() if d==A[a]==B[b]and sum(D[a,i]==d for i in Y)==sum(D[i,b]==d for i in X)==1}
def linked(A,B,M,h):
    links={a:u for (a,u),d in M.items() if d<h}
    return [(a,b,links[a],links[b])for a,b in sorted(A)if a in links and b in links and tuple(sorted((links[a],links[b])))in B]
def main():
    X,Z,C=data();R=X[87];D=X[90];T=[];K=[];W=[];delta=[];J=[]
    zero=[mutual(R[g],D[g])for g in groups]
    blocks=[int(r['block'])for r in read('blocks')]
    H={int(r['block']):complex(float(r['dx']),float(r['dy']))for r in read('fitted') if r['scheme']=='peak3'}
    peak=[mutual(R[g],D[g],H[blocks[g]])for g in groups]
    for x,y in [(1,20),(0,20),(1,15),(1,25),(1,30),(.25,20),(.5,20),(.75,20),(1.25,20),(1.5,20)]:
        V=pairsets(X,Z,x,y)
        if x==1 and y==20:base=V
        if x==0:xy=V
        n,m=[sum(map(len,V[k]))for k in members]
        same=sum(C[a]==C[b]for r in V[87]for a,b in r)
        cap=sum(min(len(a),len(b))for a,b in zip(*V.values()))
        joint=sum(bool(a)and bool(b)for a,b in zip(*V.values()))
        for s,L in [('zero',zero),('peak3',peak)]:
            for gate in gates:
                A=[(g,*i)for g in groups for i in linked(V[87][g],V[90][g],L[g],gate)]
                T.append((x,y,s,gate,n,same,n-same,m,joint,cap,len(A)))
                if x==1 and y==20:
                    for p in A:K.append((s,'xy',gate,*p))
    for s,L in [('zero',zero),('peak3',peak)]:
        offsets={g:[Z[87,a]-Z[90,b]for (a,b),d in L[g].items() if d<10]for g in groups}
        for q in sorted(H):
            dz=median(z for g in groups if blocks[g]!=q for z in offsets[g])
            delta.append((s,q,dz))
            for g in groups:
                if blocks[g]!=q:continue
                t=0j if s=='zero'else H[q]
                for w,u in [('xyz',0),('xyz_crossfit',dz)]:
                    M=hits3(R[g],D[g],g,Z,t,u)
                    for gate in gates:
                        A=linked(base[87][g],base[90][g],M,gate)
                        for p in A:K.append((s,w,gate,g,*p))
    for s,w,h in product(['zero','peak3'],['xy','xyz','xyz_crossfit'],gates):
        J.append((s,w,h,sum(p[:3]==(s,w,h)for p in K)))
    write('rematch','scale cutoff scheme gate R R_same R_cross D joint_groups arbitrary_cap repeat',T)
    write('depth_offsets','scheme block dz',delta)
    write('rematch_examples','scheme connections gate group a b u v',K)
    write('links_3d','scheme connections gate repeat',J)
    coords=o.load()
    for typename in ('fresh','filtered'):
        for gate in gates:
            F=[];span=256*o.S;h=gate*o.S
            for g,(A,B) in enumerate(coords):
                R0=base[87][g];D0=base[90][g]
                if typename=='filtered':R0=R0&xy[87][g];D0=D0&xy[90][g]
                for a,b in sorted(R0):
                    for j,k in sorted(D0):
                        for u,v in ((j,k),(k,j)):
                            c=[];L=[]
                            for i,l in [(a,u),(b,v)]:
                                x=A[i][0]-B[l][0];y=A[i][1]-B[l][1]
                                c.append((x,y));assert max(abs(x),abs(y))+h<span
                                for p,q in [(A[i][0]-B[z][0],A[i][1]-B[z][1])for z in B if z!=l]+[(A[z][0]-B[l][0],A[z][1]-B[l][1])for z in A if z!=i]:
                                    dx=2*(p-x);dy=2*(q-y)
                                    L.append((dx,dy,p*p+q*q-x*x-y*y,abs(dx)+abs(dy)))
                            if o.d2(*c)<4*h*h:F.append(((g,a,b,u,v),*c,L))
            t,n,L=o.solve(F,span,h)
            A=o.hits(F,*t,h*h);assert len(A)==n
            W.append((typename,gate,len(F),len(o.hits(F,0,0,h*h)),n,max(v for _,v in L),*t,t[0]/o.S,t[1]/o.S))
    write('ceiling3d','candidates gate events zero best upper x_integer y_integer dx dy',W)
if __name__=='__main__':main()
