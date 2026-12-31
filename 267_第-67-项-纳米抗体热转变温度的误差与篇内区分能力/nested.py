"""Split the group-of-rank term into a method and a within-method group."""
from cube import *
def layers(s,x,rows):
    method=[];paper=defaultdict(list);local=defaultdict(list)
    for i in s:
        r=rows[i]
        method.append(r['method'])
        paper[r['method']].append(r['group'])
        local[r['group']].append(i)
    return sorted(x),method,paper,local
def rebuild(V,M,P,R):
    it={k:iter(v) for k,v in P.items()}; jt={k:iter(v)for k,v in R.items()}
    z=[None]*len(M)
    for v,m in zip(V,M):
        i=next(jt[next(it[m])])
        assert z[i]==None
        z[i]=v
    return z
def nested(g,label):
    rows=sum(g.values(),[])
    x,y,z=[vec(rows,k)for k in ['old','new','target']]
    wt={'rows':[1]*len(rows),'papers':[1/len(g[r['group']])for r in rows]}
    detail=[];cells=[];summ=[]
    for t,(a,b) in enumerate(product(ranks(x),ranks(y)),1):
        h=layers(a,x,rows),layers(b,y,rows)
        ps={i:rebuild(*[h[(i>>j)&1][j] for j in range(4)])for i in range(16)}
        assert ps[0]==x and ps[15]==y
        for mode,w in wt.items():
            v={i:fsum(q*abs(u-p)for q,u,p in zip(w,z,pred))/sum(w)for i,pred in ps.items()}
            cells.append([label,mode,t,*v.values()])
            for path in permutations(range(4)):
                i=0;d=[0]*4
                for k in path:
                    j=i+2**k;d[k]=v[i]-v[j];i=j
                name=''.join('VMPR'[k]for k in path)
                assert abs(v[0]-v[15]-sum(d))<1e-8
                detail.append([label,mode,t,name,*d])
    for mode in wt:
        for style in ['all','MP_block','PR_block']:
            rs=[r for r in detail if r[1]==mode and (style=='all' or style[:2]in r[3]or style[1::-1]in r[3])]
            assert len(rs)==t*(24 if style=='all'else 12)
            d=[avg(r[i] for r in rs)for i in range(4,8)]
            summ.append([label,mode,style,len(rows),len(g),t,sum(d),*d,*sum(([min(r[i]for r in rs),max(r[i]for r in rs)] for i in range(4,8)),[])])
    return detail,cells,summ
def run_nested():
    full={k:g for k,g in cases.items()if k in ['main','no_link','linked','no_preprints'] or k.startswith('omit_')}
    methods=[]
    for m in sorted({v[0]['method'] for v in G.values()}):
        g={k:v for k,v in G.items()if v[0]['method']==m}
        full['without_'+m]={k:v for k,v in G.items()if k not in g}
        r=sum(g.values(),[])
        q=compare(vec(r,'target'),vec(r,'old'),vec(r,'new'))
        methods.append(dict(method=m,papers=len(g),n=len(r),**q))
    out('method',methods)
    results=[nested(g,k)for k,g in full.items()]
    for i,name in enumerate(['nested_paths','nested_states','nested']):
        cols=['tie path V M P R','tie '+' '.join(f'{k:04b}'[::-1]for k in range(16)),'style n papers ties gain V M P R Vmin Vmax Mmin Mmax Pmin Pmax Rmin Rmax'][i]
        write(name,'sample weight '+cols,sum([z[i]for z in results],[]))
if __name__=='__main__':run_nested()
