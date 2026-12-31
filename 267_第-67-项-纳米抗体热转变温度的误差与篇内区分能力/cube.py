"""Recombine global sorted values, group assignments of ranks, and local orders."""
from analysis import *
from itertools import product
from math import factorial
def ranks(x):
    blocks=defaultdict(list)
    for j,q in enumerate(x):blocks[q].append(j)
    assert max(map(len,blocks.values()))<=4
    for t in product(*[list(permutations(blocks[k]))for k in sorted(blocks)]):
        yield sum(t,())
def encode(s,x,keys):
    rank=defaultdict(list);local=defaultdict(list)
    for k,i in enumerate(s):
        key=keys[i];rank[key].append(k);local[key].append(i)
    return sorted(x),rank,local
def loss(V,G,R,y,w):
    return fsum(w[i]*abs(y[i]-V[k])for key in R for k,i in zip(G[key],R[key]))/sum(w)
def cube(rows,before,after):
    x,y,z=[vec(rows,k)for k in [before,after,'target']]
    g=[r['group']for r in rows]
    counts=Counter(g)
    weights={'rows':[1]*len(x),'papers':[1/counts[k]for k in g]}
    for t,(a,b) in enumerate(product(ranks(x),ranks(y)),1):
        h=[encode(a,x,g),encode(b,y,g)]
        for kind,w in weights.items():
            v={i:loss(h[i&1][0],h[(i>>1)&1][1],h[i>>2][2],z,w)for i in range(8)}
            yield t,kind,v
def effects(v):
    for path in permutations(range(3)):
        i=0;d=[0]*3
        for k in path:
            j=i+2**k;d[k]=v[i]-v[j];i=j
        assert abs(sum(d)-v[0]+v[7])<1e-8
        yield ''.join('VGR'[k]for k in path),*d
def run():
    p=[];s=[];states=[]
    for tag,groups in cases.items():
        if tag.startswith('pooled'):continue
        rows=sum(groups.values(),[])
        for old,new in [('old','new'),('named','new'),('printed','named')]:
            tmp=defaultdict(list)
            for t,kind,v in cube(rows,old,new):
                states.append([tag,kind,old,new,t,*[v[i]for i in range(8)]])
                for path,j,k,l in effects(v):
                    p.append([tag,kind,old,new,t,path,j,k,l])
                    tmp[kind].append([t,path,j,k,l])
            for kind,r in tmp.items():
                vals=[]
                for i in [2,3,4]:
                    a=[q[i]for q in r]
                    b=[avg(q[i] for q in r if q[0]==t) for t in sorted(set(x[0]for x in r))]
                    vals.extend([avg(a),min(a),max(a),min(b),max(b)])
                s.append([tag,kind,old,new,len(r)//6,fsum(vals[::5]),*vals])
    cols='sample weight before after '
    write('states',cols+'tie 000 100 010 110 001 101 011 111',states)
    write('paths',cols+'tie path V G R',p)
    write('attribution',cols+'ties gain '+' '.join(i+j for i in 'VGR' for j in ['','_lo','_hi','_tie_lo','_tie_hi']),s)
    print(len(states),'sets of eight scores and',len(p),'paths.')
if __name__=='__main__':run()
