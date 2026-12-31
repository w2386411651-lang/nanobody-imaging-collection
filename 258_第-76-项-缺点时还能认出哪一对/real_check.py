from analysis import *
def main():
    V=defaultdict(list)
    Z={(q['method'],q['source_row']):q for q in read('source/xyz')}
    for q in read('pore/observations'):
        a=q['method'];r=Z[a,q['source_row']]
        assert q[a]==r['pore']
        x,y,z=(float(r[k])for k in ('x','y','z'))
        V[a,q[a],int(z>0)].append((x,y,int(q['s12'])))
    totals=[];objects=[]
    for h in [13.9,16,18,20,22,25]:
        for a in algs:
            records=[]
            for q in read('pore/detail'):
                if q['rule']!='raw':continue
                for b in range(2):
                    p=V[a,q[a],b];N=len(p);G=[[]for _ in p]
                    for i,j in combinations(range(N),2):
                        d=hypot(p[i][0]-p[j][0],p[i][1]-p[j][1])
                        if d<h:G[i].append((d,j));G[j].append((d,i))
                    nearest=[min(g)[1]if g and sum(d==min(g)[0]for d,j in g)==1 else None for g in G]
                    pairs={(j,i)for i,j in enumerate(nearest)if j!=None and j<i and nearest[j]==i}
                    alt={tuple(k for k,x in enumerate(p)if x[2]==s)for s,c in Counter(x[2]for x in p).items()if c==2}
                    records.append([N,sum(map(len,G))//2,sum(len(x)>1 for x in G),int(any(len(x)>1 for x in G)),len(pairs),len(alt),len(pairs&alt)])
                    if h==20:objects.append([a,q[a],b,*records[-1]])
            totals.append([a,h,*map(sum,zip(*records))])
    h='points edges ambiguous ambiguous_rings mutual angular shared'
    write('real','method radius '+h,totals)
    write('real_by_ring','method pore ring '+h,objects)
if __name__=='__main__':main()
