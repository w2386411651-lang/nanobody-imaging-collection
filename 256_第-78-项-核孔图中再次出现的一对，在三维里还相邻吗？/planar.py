"""Planar matching with spatial block hold-out. No heights or fitted pair labels."""
from analysis import *
def centroid(U):return sum(U.values())/len(U)
def fit(H,s):
    r=range(-30,31);q=range(-15,16)
    kernel={d:exp(-d*d/(2*s*s)) for d in range(-45,46)}
    K={(i,y):fsum(H[x,y]*kernel[x-i]for x in r)for i in q for y in r}
    return max((fsum(K[i,y]*kernel[y-j]for y in r),-i*i-j*j,-i,-j,complex(i,j))for i in q for j in q)[-1]
def fitblocks(X):
    R,D=X[87],X[90]
    M=list(map(centroid,R));N=list(map(centroid,D))
    U=[a-b for a,b in zip(M,N)]
    block=[0]*len(M)
    for v,fun in ((4,lambda i:M[i].real),(1,lambda i:M[i].imag)):
        for j,i in enumerate(sorted(groups,key=fun)):block[i]+=v*((4*j)//len(M))
    H=[Counter()for _ in range(16)]
    for g in groups:
        for p in R[g].values():
            for q in D[g].values():
                z=p-q;x,y=round(z.real),round(z.imag)
                if max(abs(x),abs(y))<=30:H[block[g]][x,y]+=1
    full=sum(H,Counter());T={'zero':[0j]*1218,'center':U};V=[]
    for b in range(16):
        train=[g for g in groups if block[g]!=b]
        hold=[g for g in groups if block[g]==b]
        assert train
        if not hold:continue
        C=full-H[b]
        assert C==sum((h for i,h in enumerate(H)if i!=b),Counter())
        fits={'median':complex(median(U[i].real for i in train),median(U[i].imag for i in train))}
        for s in (2,3,5):fits['peak'+str(s)]=fit(C,s)
        for a,t in fits.items():
            if a not in T:T[a]=[None]*1218
            for i in hold:T[a][i]=t
            V.append([b,len(train),len(hold),a,t.real,t.imag])
    write('fitted','block training test scheme dx dy',V)
    write('blocks','group block rx ry dx dy',[(i,block[i],M[i].real,M[i].imag,N[i].real,N[i].imag)for i in groups])
    return block,T
def main():
    X,_,_=data();R,D=X[87],X[90];block,T=fitblocks(X)
    P=[candidates(g)for g in R];Q=[candidates(g)for g in D]
    assert [sum(map(len,V))for V in (P,Q)]==[4360,1792]
    Z=[];C=[];O=[];cache={};orig={}
    for gate in gates:
        r=read('opt/result'+str(gate))[0]
        V={**T,'maximum':[complex(int(r['tx_integer']),int(r['ty_integer']))/int(r['scale'])]*1218}
        for scheme,T0 in V.items():
            links=0;total=set();seen=0
            for i,t in enumerate(T0):
                if (i,t)not in cache:cache[i,t]=match(R[i],D[i],P[i],Q[i],t)
                L,S=cache[i,t]
                m=sum(v<gate for v in L.values())
                links+=m
                W=[(*k,d)for k,d in S.items()if d<gate]
                C.append([gate,scheme,i,block[i],m,len(W)])
                for a,b,u,v,d in W:
                    p=(i,a,b,u,v)
                    assert ((R[i][a]-R[i][b])*(D[i][u]-D[i][v]).conjugate()).real>0
                    total.add(p)
                    Z.append([gate,scheme,*p,block[i],d,P[i][a,b],Q[i][tuple(sorted((u,v)))]])
                seen+=bool(W)
            if scheme in ('zero','maximum'):
                H={tuple(int(row[c]) for c in ('group','a','b','u','v'))for row in read('opt/matches'+str(gate))if int(row['zero'if scheme=='zero'else'optimal'])}
                assert H==total
            if scheme=='zero':orig[gate]=total
            O.append([gate,scheme,links,seen,len(total),len(total&orig[gate]),len(orig[gate]-total),len(total-orig[gate])])
    write('planar','gate scheme links groups pairs shared lost gained',O)
    write('correspondences','gate scheme group a b u v block link_max dR dD',Z)
    write('per_group','gate scheme group block links pairs',C)
if __name__=='__main__':main()
