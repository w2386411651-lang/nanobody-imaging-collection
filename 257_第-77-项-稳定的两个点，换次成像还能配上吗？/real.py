from geometry import *
def load():
    data=defaultdict(dict);I=defaultdict(dict);seg={}
    R=read('source/epochs')
    S=10**max(-Decimal(r[k+'12']).as_tuple().exponent for k in 'xy'for r in R)
    for r in R:
        p=(r['method'],int(r['GA']),int(r['G5M']))
        i=int(r['id'])
        for j in range(1,13):
            x,y,s=[r[v+str(j)]for v in 'xys']
            key=(*p,'NR' if int(s)>8 else 'CR')
            assert i not in data[key,j]
            data[key,j][i]=complex(float(x),float(y))
            if j==12:
                seg[p[0],i]=int(s)
                I[key][i]=(int(Decimal(x)*S),int(Decimal(y)*S))
    keys=sorted({k for k,j in data})
    assert len({(a,b)for m,a,b,e in keys})==942
    return keys,data,I,seg,S
def xy(z):return (z.real,z.imag)
def main():
    keys,data,I,seg,S=load()
    rows=[];W=[];curves=[];checks=[];ep=[];rr=[]
    for m in algs:
        for j in range(1,13):
            vals=[];err=wide=0.;total=terms=points=multi=0
            for key in keys:
                if key[0]!=m:continue
                g=data[key,j];P,C=pairs(g)
                points+=len(g);multi+=sum(x>=2 for x in C.values())
                if j==12:
                    h,n,z=verify(I[key],S,P,g)
                    total+=h;terms+=n;wide=max(z,wide)
                    sectors=Counter(seg[m,i]for i in g)
                st=0
                for a,b in P:
                    record,s,l,T=critical(g,a,b)
                    q,ids,v=record
                    err=max(err,residual(g,record))
                    vals.append((q,s,l))
                    if j!=12:continue
                    method='cutoff' if len(v)==2 else 'rival'
                    hit=int(seg[m,a]==seg[m,b]and sectors[seg[m,a]]==2)
                    comp=int(max(C[a],C[b])>1)
                    rows.append((*key,a,b,len(g),comp,hit,abs(g[a]-g[b]),s,q,l,method,*ids,*(['']*(3-len(ids)))))
                    for i,z in zip(ids,v):
                        W.append((*key,a,b,i,*xy(g[i]),*xy(z),q))
                    st+=int(q>2)
                if j==12:rr.append((*key,len(g),len(P),st))
            assert err<1e-10
            if j==12:
                checks.append((m,S,points,multi,len(vals),terms,total,format(wide,'.6g'),format(err,'.6g')))
                assert len(vals)==dict(GA=1163,G5M=2561)[m]
            for e in steps:
                n,s,l=[sum(v[k]>e for v in vals)for k in range(3)]
                ep.append((m,j,e,len(vals),s,n,l,n-s,l-n,n/len(vals),n/942))
            if j==12:
                for k in range(401):
                    e=k/40
                    n,s,l=[sum(v[jj]>e for v in vals)for jj in range(3)]
                    curves.append((m,e,s,n,l))
    write('pairs','method GA G5M ring a b points multiple sector d simple critical length limit anchor partner third',rows)
    write('witness','method GA G5M ring a b point x y moved_x moved_y radius',W)
    write('iteration','method iteration eps pairs simple robust length added unsafe fraction per_pore',ep)
    write('curve','method eps simple robust length',curves)
    write('rings','method GA G5M ring points pairs robust2',rr)
    write('numerics','method scale points multi pairs rivals inequalities width_nm max_residual_nm',checks)
    summary=[]
    for m in algs:
        for subset,fn in [('all',lambda r:1),('CR',lambda r:r[3]=='CR'),('NR',lambda r:r[3]=='NR'),('multiple',lambda r:r[7]),('single',lambda r:not r[7]),('sector',lambda r:r[8]),('other',lambda r:not r[8])]:
            A=[r for r in rows if r[0]==m and fn(r)]
            for e in steps:
                s,n,l=[sum(r[k]>e for r in A)for k in (10,11,12)]
                summary.append((m,subset,e,len(A),sum(r[13]=='rival'for r in A),median(r[11]for r in A),s,n,l,n-s,l-n,n/len(A)))
    write('summary','method subset eps pairs rival median simple robust length added unsafe share',summary)
if __name__=='__main__':main()
