"""Within-record comparisons against earlier aligned coordinate tables."""
from real import *
def disp(g,y,K):
    X=sum(g[i]for i in K)/len(K);Y=sum(y[i]for i in K)/len(K)
    q=sum((g[i]-X)*(y[i]-Y).conjugate()for i in K)
    n=q/abs(q) if abs(q)>0 else 1
    return max(abs(g[i]-X-n*(y[i]-Y))for i in K)
def main():
    keys,data,I,seg,S=load()
    W=[];Z=[];A=[];table=defaultdict(Counter)
    for key in keys:
        m,i,j,r=key
        old=data[key,12];P,_=pairs(old)
        tests={(a,b):critical(old,a,b)for a,b in P}
        for h in range(1,12):
            K=(m,i,j,('CR' if r=='NR'else 'NR'))
            one=data[key,h];two=data[K,h]
            assert set(one).isdisjoint(two) and set(one)|set(two)==set(old)|set(data[K,12])
            E=set(pairs(one)[0]);L=set(pairs(two)[0])
            for a,b in P:
                (q,_,_),s,t,T=tests[a,b]
                kind='same' if a in one and b in one else 'flip' if a in two and b in two else 'split'
                y=one if kind=='same' else two
                hit=(a,b)in (E|L); keep=(a,b)in E
                reason='ok' if hit else ('split' if kind=='split'else 'length' if abs(y[a]-y[b])>=20 else 'rival')
                added=lost=whole=local=simp=0
                delta=ratio=''
                if kind!='split':
                    added=len(y.keys()-old.keys());lost=len(old.keys()-y.keys())
                    if not added:
                        delta=disp(old,y,sorted(y))
                        whole=int(delta+1.e-9<q);simp=int(delta+1.e-9<s)
                        ratio=disp(old,y,(a,b))/t
                        for ids,v in T.items():
                            if ids[2]in y:ratio=max(ratio,disp(old,y,ids)/v)
                        local=int(ratio<1-1.e-9)
                        assert hit or not(whole or local)
                W.append((*key,a,b,q,h,kind,added,lost,int(hit),int(keep),reason,delta,simp,whole,ratio,local))
                for sub in (['all','over2' if q>2 else 'upto2']):
                    v=table[m,sub,h];v['total']+=1;v[kind]+=1;v['additional']+=bool(added)
                    v['same_hit']+=keep;v['either_hit']+=hit;v[reason+'_out']+=1
                    if kind!='split'and not added:
                        v['comparable']+=1;v['actual']+=hit;v['simple']+=simp;v['whole']+=whole
                        v['local']+=local;v['union']+=max(whole,local)
    labels='total same flip split additional comparable actual simple whole local union same_hit either_hit length_out rival_out'
    for m in algs:
        for sub in ['all','over2','upto2']:
            tot=Counter()
            for h in range(1,13):
                c=table[m,sub,h] if h<12 else tot.copy()
                tot+=c
                Z.append([m,sub,h if h<12 else 'pool']+[c[k]for k in labels.split()])
    grouped=defaultdict(list)
    for row in W:grouped[row[:7]].append(row)
    assert len(grouped)==3724
    for ids,v in grouped.items():
        assert len(v)==11
        A.append((*ids,sum(r[11]for r in v),sum(r[12]for r in v),sum(r[8]=='split'for r in v),sum(r[8]=='flip'for r in v)))
    write('visits','method GA G5M ring a b radius iteration kind added lost either_hit same_hit reason displacement simple whole ratio local',W)
    write('transfer','method subset iteration '+labels,Z)
    write('persistence','method GA G5M ring a b radius either_hits same_hits split flip',A)
if __name__=='__main__':main()
