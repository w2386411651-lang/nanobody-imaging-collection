"""Post-hoc descriptive discrimination within a single nucleus."""
from analysis import *
from random import Random
def execute():
    K=lambda r:(r['member'] if 'member'in r else r['source'],r['group_input'],r['i'],r['j'])
    D={K(r):r for r in read('resi/pairs')}
    L=read('resi/cross_pairs');assert len(L)==len(D)==6152
    Z=[];CI=[]
    for source,sub in product(['87','90'],['linked','all']):
        V=[]
        for r in L:
            if r['source']!=source or sub=='linked' and r['both_linked']=='0':continue
            a=D[K(r)];assert abs(float(a['exact_nm'])-float(r['exact_nm']))<1e-9
            V.append((int(r['group_input']),int(r['repeated']),int(float(a['distance_nm'])),*[float(a[k+'_nm'])for k in ['gate_radius','simple','exact']]))
        def stats(k,mode):
            bins=defaultdict(list)
            for v in V:bins[{'all':0,'nm':v[2],'group':v[0]}[mode]].append(v)
            order=[];pairs=area=ties=0
            for b in sorted(bins):
                pos=neg=0;S=defaultdict(list)
                for v in bins[b]:S[v[k]].append(v)
                for j in sorted(S):
                    pp=sum(r[1]for r in S[j]);nn=len(S[j])-pp
                    area+=pp*(neg+nn/2);ties+=pp*nn
                    neg+=nn;pos+=pp
                    assert len(S[j])==1 or mode!='all' or len({v[k]for v in S[j]})==1
                    if mode=='all':order.append([(v[0],v[1])for v in S[j]])
                pairs+=pos*neg
            return pairs,area/pairs if pairs else '',ties,order
        def weighted(orders):
            plan=[v[0] for v in orders if len(v)==1]
            if len(plan)==len(orders):
                def auc(W):
                    n=p=h=0
                    for g,t in plan:
                        if t:h+=n*W[g];p+=W[g]
                        else:n+=W[g]
                    return h/(p*n)
            else:
                def auc(W):
                    n=p=h=0
                    for group in orders:
                        pp=nn=0
                        for g,t in group:
                            if t:pp+=W[g]
                            else:nn+=W[g]
                        h+=(n+nn/2)*pp;n+=nn;p+=pp
                    return h/(n*p)
            return auc
        B=[]
        for idx,name in enumerate(['length','simple','exact'],3):
            for mode in ['all','nm','group']:
                n,area,ties,order=stats(idx,mode)
                Z.append((source,sub,name,mode,len(V),sum(v[1]for v in V),n,ties,area))
                if mode=='all':
                    B.append(weighted(order));assert abs(B[-1]([1]*1218)-area)<1e-12
        E=[[],[]];rng=Random(771232)
        for b in range(2000):
            W=[0]*1218
            for i in range(1218):W[rng.randrange(1218)]+=1
            a,b,c=[fn(W)for fn in B]
            E[0].append(c-a);E[1].append(c-b)
        for k,t in enumerate(E):
            t.sort()
            def q(p):
                v=1999*p;i=int(v);return t[i]+(t[i+1]-t[i])*(v-i)
            CI.append((source,sub,['length','simple'][k],B[2]([1]*1218)-B[k]([1]*1218),q(.025),q(.975)))
    write('scores','source subset score strata n reproduced combinations tied auc',Z)
    write('resample','source subset baseline difference low high',CI)
if __name__=='__main__':execute()
