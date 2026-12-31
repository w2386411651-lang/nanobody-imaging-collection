"""Preserve xy and membership, shuffle axial readings within each conventional group."""
from analysis import *
def main():
    X,Z,_=data()
    R=read('axial_pairs')
    M=['zero','peak3']
    P={s:[]for s in M}
    D=X[90];idx={i:j for g in groups for j,i in enumerate(D[g])}
    for r in R:
        if r['gate']!='10' or r['scheme']not in M:continue
        a,b,u,v=[int(r[c])for c in 'abuv']
        P[r['scheme']].append((int(r['group']),idx[u],idx[v],Z[87,a]-Z[87,b]))
    used=sorted(set(p[0]for a in P.values()for p in a))
    W={g:[Z[90,i]for i in D[g]]for g in used}
    rng=Random(781231);perms=[];outrows=[]
    for b in range(2001):
        L={g:list(W[g])for g in used}
        if b:
            for g in used:rng.shuffle(L[g])
        for s in M:
            A=[(a,L[g][u]-L[g][v])for g,u,v,a in P[s]]
            vals=[abs(a-b)for a,b in A]
            perms.append((s,b,median(vals),sum(a*b>0 for a,b in A),sum(min(abs(a),abs(b))>=25 for a,b in A)))
    for s in M:
        U=[r for r in perms if r[0]==s]
        for j,k in enumerate(('median','sign','large'),2):
            a=U[0][j];H=[r[j]for r in U[1:]]
            outrows.append((s,k,a,min(H),quantile(H,.025),median(H),quantile(H,.975),max(H),sum(v<=a if k=='median'else v>=a for v in H)))
    write('randomization','scheme statistic observed min low median high max extreme',outrows)
    write('permutations','scheme index abs_error same_sign large',perms)
if __name__=='__main__':main()
