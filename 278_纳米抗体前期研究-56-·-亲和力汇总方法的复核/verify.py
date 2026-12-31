"""Independent finite-sample and interval checks. No floating-point acceptance tolerance."""
from actual import *
from collections import defaultdict
from diagnostic import probe,shape
def displayed_3(s):
    # First retain 15 significant decimal digits to remove XML binary storage tails.
    q=F(s)
    def rd(z,k):
        u=unit(z,k)
        return (z/u+F(1,2)).__floor__()*u
    return rd(rd(q,15),3)
def verify_candidates():
    totals=[]
    for table in inp('source/table'):
        p=table['panel'];orig=[r for r in inp('source/visible')if r['panel']==p]
        for fil in ['reconciled','display_case']:
            data=[r for r in inp(fil)if r['panel']==p]
            assert [r['sheet_row']for r in orig]==[r['sheet_row']for r in data]
            n=len(data)
            err=[]
            for key,e in zip('XYZ','uvw'):
                val=[{'X':F(q['x']),'Y':F(q['x'])*F(q['z']),'Z':F(q['z'])}[key]for q in data]
                for d,a in zip(orig,val):
                    y=F(d[key]) if fil=='reconciled'else displayed_3(d[key])
                    err.append(abs(a-y)/unit(F(d[key]),3))
                m,h=parse(table[key]);v,k=parse(table[e])
                assert (m-h/2)**n<prod(val)<(m+h/2)**n
                vs=sum((i-j)**2 for i,j in combinations(val,2))/(n*(n-1))
                assert (v-k/2)**2<vs<(v+k/2)**2
            assert max(err)<F(1,2)
            totals.append((p,fil,n,format(float(max(err)),'.8g')))
    print('Verified constructed summaries and products:',totals)
def verify_data():
    assert len(inp('source/visible'))==11
    for t in inp('source/table'):
        r=[s for s in inp('source/visible')if s['panel']==t['panel']]
        for key,e in zip('XYZ','uvw'):
            vals=[F(s[key])for s in r];n=len(vals)
            m,h=parse(t[key]);v,k=parse(t[e])
            assert (m-h/2)**n<prod(vals)<(m+h/2)**n
            ss=(sum(u**2 for u in vals)-sum(vals)**2/n)/(n-1)
            assert (v-k/2)**2<ss<(v+k/2)**2
        # Direct, separately rounded rates also reproduce the KD and SD summaries.
        q=[F(z['Y'])/F(z['X'])for z in r]
        assert all(exact(q,t['Z'],t['w']))
        for pad in ['0','1/2','1']:
            z=[d for d in inp('subsets')if d['padding']==pad and d['panel']==t['panel']]
            assert len(z)==2**n-n-1
            assert [int(y['size'])for y in z if y['both_not_excluded']=='1']==([] if t['panel']=='E' else [n])
            assert [int(y['size'])for y in z if y['table_not_excluded']=='1']==[n]
    for w,c in [('1/2',(17,13,9,1)),('1',(13,9,17,1))]:
        d=[r for r in inp('comparison')if r['width']==w]
        assert len(d)==40 and tuple(sum(int(r['count'])==j for r in d)for j in (1,2,3,0))==c
    assert len(inp('trials'))==16 and all(t['decimal2']=='1'for t in inp('trials'))
    assert sum(int(t['d3'])for t in inp('programs')if t['input']=='ratio' and t['panel']!='control'and t['trial']=='as_is')==3
    print('PASS: 12 summaries, 83 subsets at three tolerances, 80 comparisons and 16 program controls.')
if __name__=='__main__':verify_candidates();verify_data()
