"""Hold the projected correspondences fixed, then inspect archived axial coordinates."""
from analysis import *
def closest(X,Z,k):
    H={}
    for p,x in X.items():
        L=sorted((abs(x-y)**2+(Z[k,p]-Z[k,q])**2,q)for q,y in X.items() if q!=p)
        if L and (len(L)==1 or L[0][0]<L[1][0]):H[p]=L[0][1]
    return {(p,q)for p,q in H.items()if H.get(q)==p}
def signflip(rows):
    S=Counter()
    for r in rows:S[r['group']]+=r['sign']
    obs=sum(S.values());Q=Counter({0:1})
    for w in S.values():
        if not w:continue
        T=Counter()
        for k,v in Q.items():T[k+w]+=v;T[k-w]+=v
        Q=T
    cases=sum(Q.values())
    extreme=sum(v for k,v in Q.items()if abs(k)>=abs(obs))
    return sum(w!=0 for w in S.values()),extreme,cases,format(extreme/cases,'.10g')
def loadrows(X,Z,chan):
    N={k:[closest(X[k][i],Z,k)for i in groups]for k in members}
    idx=lambda r:tuple(int(r[v])for v in ('group','a','b','u','v'))
    keys=defaultdict(set)
    for r in read('correspondences'):keys[int(r['gate']),r['scheme']].add(idx(r))
    for r in read('secure'):
        if r['epsilon']=='2':keys[int(r['gate']),'secure2'].add(idx(r))
    for r in read('maxima'):
        if r['gate']=='10':keys[10,'opt'+r['solution']].add(idx(r))
    blocks={int(r['group']):int(r['block']) for r in read('blocks')}
    for (gate,scheme),V in keys.items():
        rows=[]
        for g,a,b,u,v in sorted(V):
            alpha=Z[87,a]-Z[87,b];beta=Z[90,u]-Z[90,v]
            L=abs(alpha-beta);W=abs(alpha+beta)
            dR=hypot(abs(X[87][g][a]-X[87][g][b]),alpha)
            dD=hypot(abs(X[90][g][u]-X[90][g][v]),beta)
            mR=(a,b)in N[87][g];mD=(u,v)in N[90][g]
            same=chan[a]==chan[b];ok=mR and mD and max(dR,dD)<20
            rows.append(dict(gate=gate,scheme=scheme,group=g,a=a,b=b,u=u,v=v,block=blocks[g],roundA=chan[a],roundB=chan[b],same=int(same),alpha=alpha,beta=beta,direct=L,swap=W,sign=(L<W)-(L>W),dR=dR,dD=dD,mR=int(mR),mD=int(mD),pass3=int(ok)))
        yield gate,scheme,rows
def stats(g,s,v,sub):
    n=len(v);cnt=Counter(r['sign']for r in v)
    return (g,s,sub,n,cnt[1],cnt[-1],cnt[0],median(r['direct']for r in v),median(r['swap']for r in v),median(r['swap']-r['direct']for r in v),*signflip(v))
def evaluate():
    X,Z,chan=data();A=[];S=[];C=[];Y=[];Q={}
    for g,s,rows in loadrows(X,Z,chan):
        Q[g,s]=rows;A+=rows
        for sub,cond in [('all',lambda r:1),('large',lambda r:min(abs(r['alpha']),abs(r['beta']))>=25),('other',lambda r:min(abs(r['alpha']),abs(r['beta']))<25),('same',lambda r:r['same']),('cross',lambda r:not r['same']),('near',lambda r:r['pass3']),('far',lambda r:not r['pass3'])]:
            v=[r for r in rows if cond(r)]
            if v:S.append(stats(g,s,v,sub))
        for t in (15,20,25,30):
            R=sum(r['dR']<t for r in rows);D=sum(r['dD']<t for r in rows)
            d=sum(max(r['dR'],r['dD'])<t for r in rows)
            a=sum(r['mR'] and r['dR']<t for r in rows);b=sum(r['mD'] and r['dD']<t for r in rows)
            n=sum(r['mR'] and r['mD'] and max(r['dR'],r['dD'])<t for r in rows)
            C.append([g,s,t,len(rows),R,D,d,a,b,n,len(rows)-d,d-n])
        def band(v):return sum(abs(v)>=t for t in (10,20,25,40,70))
        bands=Counter((band(r['alpha']),band(r['beta']))for r in rows)
        for a in range(6):
            for b in range(6):Y.append([g,s,a,b,bands[a,b]])
    out('axial_pairs',A)
    write('axial','gate scheme subset n win loss tie median_direct median_swap median_gain blocks extreme cases p',S)
    write('depth','gate scheme cutoff n distance_R distance_D distance_both mutual_R mutual_D both excluded_distance excluded_competition',C)
    write('spans','gate scheme band_R band_D n',Y)
    return Q
def boot(Q):
    Y=sorted({int(r['block'])for r in read('blocks')});assert len(Y)==14
    P=[];U=[]
    for (g,s),A in Q.items():
        if s not in ('peak2','peak3','peak5','median','center'):continue
        B=Q[g,'zero']
        vals=[]
        for k in Y:
            W=[sum(r['block']==k for r in v)for v in (B,A)]+[sum(r['pass3']for r in v if r['block']==k)for v in (B,A)]
            vals.append((W[1]-W[0],W[3]-W[2]))
            P.append((g,s,k,*W,*vals[-1]))
        rng=Random(781232);C=[];D=[]
        for _ in range(2000):
            sample=[rng.choice(vals)for _ in Y]
            C.append(sum(x for x,y in sample));D.append(sum(y for x,y in sample))
        for j,(k,V) in enumerate([('xy',C),('xyz',D)]):
            U.append((g,s,k,sum(x[j]for x in vals),quantile(V,.025),quantile(V,.975),sum(t>0 for t in V)))
    write('held','gate scheme block xy_base xy_shift xyz_base xyz_shift delta_xy delta_xyz',P)
    write('bootstrap','gate scheme criterion delta low high positive',U)
if __name__=='__main__':boot(evaluate())
