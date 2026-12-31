"""Independent check of the upper and lower certificates. No network optimizer used."""
import csv,math,hashlib
from itertools import combinations,permutations
from collections import defaultdict
from pathlib import Path
from fractions import Fraction as Q
def get(f):return list(csv.DictReader(Path(f+'.csv').read_text(encoding='utf8').splitlines()))
def raw(source,e):
    rows=defaultdict(dict);d=defaultdict(dict)
    for z in get('source/'+source):
        k=z['column'];r=z.get('id',z.get('candidate_id'))
        if r=='N14'or k not in 'ABCD' or source=='vector'and z['figure']!='13':continue
        v=Q(z['value']);step=Q(z['pixel_nM'])
        if source=='vector':
            err=abs((Q(z['position'])-Q(z['origin']))/Q(z['points_per_nM'])-v)
            assert err<Q(1,10000)
        else:assert abs((Q(z['px'])-Q(z['origin']))*1200/(Q(z['end1200'])-Q(z['origin']))-v)<Q(1,10000)
        assert k not in rows[r]
        rows[r][k]=max(0,v-e*step),v+e*step
    assert len(rows)==39 and all(sorted(x)=='A B C D'.split()for x in rows.values())
    return rows
def test(source,e):
    t=raw(source,e)
    def same(x):return x['read']==source and Q(x['width'])==e
    g=defaultdict(list);seen=set()
    for x in filter(same,get('obstructions')):
        r=x['id'];assert r not in seen;seen.add(r)
        i,j=x['from'],x['to'];lo=t[r][i][0];hi=t[r][j][1]
        assert (lo,hi)==(Q(x['lower']),Q(x['upper']))
        g[x['group']].append((i,j,lo,hi))
    for path in g.values():
        assert [x[0]for x in path]==[x[1]for x in path[-1:]+path[:-1]]
        assert math.prod(x[2]for x in path)>math.prod(2*x[3]for x in path)
    # Each disjoint cycle rules out at least one distinct row, irrespective of calibration.
    upper=39-len(g)
    z,=[z for z in filter(same,get('consensus'))if z['limit']=='2'and z['scope']=='complete'and z['mode']=='possible']
    c={x[0]:Q(x[2:])for x in z['multipliers'].split('|')}
    good=set()
    for k,row in t.items():
        l=max(c[j]*v[0]for j,v in row.items())
        h=min(c[j]*v[1]for j,v in row.items())
        if l<=2*h:
            chosen=[max(c[j]*v[0],l/2)for j,v in row.items()]
            assert max(chosen)<=2*min(chosen)
            good.add(k)
    assert good==set(z['witness'].split('|')) and len(good)==upper==int(z['maximum'])
    assert upper==(28 if e else 27)
    print(source,e,'upper = lower =',upper)
for source in ['vector','raster']:
    for e in (0,1,2):test(source,e)
t=raw('vector',1);s=raw('raster',1)
for k in s:
    for pair in ('AC','BD'):
        assert [j for j in t if all(max(t[j][a][0],s[k][a][0])<=min(t[j][a][1],s[k][a][1])for a in pair)]==[k]
trio=['N18','N31','N11']
for a,b in combinations('ACD',2):
    low=max(t[i][a][1]/t[i][b][0]for i in trio)
    high=max(t[i][b][1]/t[i][a][0]for i in trio)
    assert low*high<4
prod=math.prod(t[k][a][0]/t[k][b][1]for k,a,b in zip(trio,'ACD','CDA'))
assert prod>9
# Check the single-reading counterexample to inference about fit uncertainty.
inner={(q['id'],q['column']):(Q(q['lo']),Q(q['hi']))for q in get('source/inner')}
assert inner['N31','D'][0]<=150<=inner['N31','D'][1]
point=raw('vector',0)
for i in trio:
    x=[point[i][j][0]for j in 'ACD']
    if i=='N31':x[2]=Q(150)
    w=[x[0],x[1]*Q(52,100),x[2]*Q(52,100)]
    assert max(w)<=2*min(w)
byrow=defaultdict(dict);co={}
for q in get('within_bars'):
    k,c=q['id'],q['column']
    x=Q(q['value']);lo,hi=inner[k,c]
    assert lo<=x<=hi
    assert co.setdefault(c,Q(q['factor']))==Q(q['factor'])
    byrow[k][c]=x*co[c]
assert len(byrow)==33
for r in byrow.values():assert len(r)==4 and max(r.values())<=2*min(r.values())
assert len(get('tso_trials'))==729 and len(get('source/raster'))==205
assert len(get('source/vector'))==310
assert sum(x['check']=='pop_witness_1px'for x in get('subsets'))==2
h=Path('SHA256SUMS.txt')
if h.exists():
    for line in h.read_text(encoding='utf8').splitlines():
        check,path=line.split('  ',1)
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==check,path
print('PASS: disjoint certificates, one-pixel matching, three-instrument example, fit-bar witness, checksums if supplied')
