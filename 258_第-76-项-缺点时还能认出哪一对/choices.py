"""Enumerate every retained set. The tie limits and the oracle use later records only for bounds."""
from measure import *
def bits(X,P):
    A=cdist(X,P)<5
    return [int.from_bytes(np.packbits(y,bitorder='little').tobytes(),'little') for y in A.T]
def grid(M,S):
    u=0
    for i in S:u|=M[i]
    return u.bit_count()
rules=['all','uniform','n','input','middle','oracle']
def main():
    D=predictions();Q=defaultdict(list);rows=[];kernelrows=[];moment=[]
    for q in read('source/weight'):Q[q['sample'],int(q['id']),q['method']].append(q)
    for s in batches:
        for i,f,X,e,V,tr,Y in recover(s):
            if tr is None or tr[-1].max()>=.05:continue
            P=[np.asarray(D[s,i,a],float).reshape(-1,2)for a in algs]
            k=min(map(len,P));W=[V,Y[(f>=15000)&(f<25000)],Y[f>=25000]]
            assert min(map(len,W))>0
            for a,p in zip(algs,P):
                G=Q[s,i,a];N=[int(q['weight'])for q in G]
                assert len(N)==len(p)
                B=[bits(x,p)for x in W];M=len(p)
                L=[]
                for T in combinations(range(M),k):
                    v,w,t=[grid(z,T)for z in B]
                    L.append((sum(N[j]for j in T),v,w,t,w+t))
                assert len(L)==comb(M,k)
                for target in ['late','last']:
                    R=([4,len(W[1])+len(W[2])] if target=='late'else [3,len(W[2])])
                    j,n=R
                    measures=['all','uniform','n','input','oracle']if j==4 else rules
                    for r in measures:
                        if r=='all':values=[sum(grid(z,range(M))for z in B[1:])if j==4 else grid(B[2],range(M))]
                        elif r in ['uniform','oracle']:values=[u[j]for u in L]
                        else:
                            index={'n':0,'input':1,'middle':2}[r]
                            q=max(u[index]for u in L);values=[u[j]for u in L if u[index]==q]
                        val=max(values) if r=='oracle'else avg(values)
                        rows.append([s,i,a,len(p),k,len(L),target,r,n,len(values),float(val/n),min(values)/n,max(values)/n])
                z=Y[f>=15000]
                if k:
                    w=np.array(N)/sum(N)
                    for r in [2.5,5,10]:
                        val=2*np.sum(w*np.exp(cdist(z,p,'sqeuclidean')*(-.5/r**2)).mean(0))-w@np.exp(cdist(p,p,'sqeuclidean')*(-.5/r**2))@w
                        kernelrows.append([s,i,a,r,float(val)])
                bad=bad1=outside=0;errors=[]
                for q,n in zip(G,N):
                    mu=float(q['frame']);v=float(q['sd'])**2
                    outside+=int(not 0<=mu<15000)
                    bad+=int(v>mu*(14999-mu)+10)
                    bad1+=int(v*(n-1)/n>mu*(14999-mu)+10)
                    errors.append(abs(mu*n-round(mu*n)))
                moment.append([s,i,a,len(V),M,sum(N),outside,bad,bad1,max(errors,default=0.)])
        print(s,len(rows),flush=True)
    write('source/choices','sample id method points k sets window rule denominator tied score lower upper',rows)
    write('source/weighted','sample id method width score',kernelrows)
    write('source/moment','sample id method input n sums frame_out var_out sample_var_out max_rounding',moment)
if __name__=='__main__':main()
