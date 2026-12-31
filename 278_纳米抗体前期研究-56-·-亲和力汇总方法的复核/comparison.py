from base import *
import geometric, geo2
def main():
    g=geometric.run()
    g.update({('reported',str(i),w):r for (i,w),r in geo2.run().items()})
    J=inp('source/joint');ans=[]
    prior=inp('source/classification')
    for old in J:
        tab,i,w=old['table'],old['row'],old['width']
        r,=[q for q in prior if (q['table'],q['row'],q['width'])==(tab,i,w)and
            (q['error']=='SEM'if tab=='reported'else q['error']=='SD' and q['n']=='3')]
        assert g[tab,i,w]!='unknown'
        s=''.join(p for p,z in zip('PRG',[r['P']=='1',r['R']=='yes',g[tab,i,w]=='yes'])if z)
        assert s.replace('G','')=={'neither':'','P_only':'P','R_only':'R','distinct':'PR','identical':'PR'}[old['status']]
        rec=next(x for x in inp('source/'+tab) if x['row']==i)
        (a,A),(b,B),(c,C),*_=box(rec,F(w))
        edge=int('G'in s and (a*c==B or A*C==b))
        assert bool(edge)==(tab=='external' and i=='5'and w=='1')
        ans.append((tab,r['block'],i,w,r['n'],old['status'],s or 'none',len(s),edge))
    assert len(ans)==len(g)==80
    put('comparison','table block row width n previous compatible count G_endpoint_only',ans)
    for w in ('1/2','1'):
        for block in ('AB','CD','E','ABCDE'):
            c=Counter(r[6] for r in ans if r[3]==w and r[1]in block)
            print(w,block,c)
if __name__=='__main__':main()
