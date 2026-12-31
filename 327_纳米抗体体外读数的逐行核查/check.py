"""Offline checks on the released numbers only. No source database required."""
from pathlib import Path
import csv, hashlib, json, math, statistics, itertools

def corr(a,b):
    n=len(a)
    return (n*sum(x*y for x,y in zip(a,b))-sum(a)*sum(b))/math.sqrt(
        (n*sum(x*x for x in a)-sum(a)**2)*(n*sum(y*y for y in b)-sum(b)**2))
def review():
    rows=list(csv.DictReader(Path('trace.csv').read_text('utf8').splitlines()))
    z=json.loads(Path('summary.json').read_bytes())
    def col(c):
        return [float(r[c]) for r in rows]
    a,b,c,d,y=map(col,['db_tm','paper_tm','db_kd','paper_kd','paper_cd_percent'])
    j=[int(t)-1 for t in col('source_row_by_name')]
    assert len(rows)==6 and sorted(j)==list(range(6))
    assert [a[i] for i in j]==b and [c[i] for i in j]==d
    matches=[p for p in itertools.permutations(range(6)) if [a[i] for i in p]==b]
    both=[p for p in matches if [c[i] for i in p]==d]
    assert len(matches)==2 and both==[tuple(j)]
    assert sum(x!=u for x,u in zip(a,b))==sum(x!=u for x,u in zip(c,d))==z['mismatched']==4
    assert sorted(zip(a,c))==sorted(zip(b,d))
    assert [x-u for x,u in zip(a,b)]==z['temperature_gap']
    assert sum(map(abs,z['temperature_gap']))==32
    loo=[]
    for x,k in [(b,'local_table'),(a,'local_name_only')]:
        assert math.isclose(corr(x,y),z[k]['pearson'])
        loo.append([corr(x[:i]+x[i+1:],y[:i]+y[i+1:]) for i in range(6)])
    assert min(loo[0])>0>max(loo[1])
    assert [v['csv_line'] for v in rows]==list(map(str,[23,30,227,228,229,230]))
    for k,both_rows in [('direct',False),('with_mean',True)]:
        gap=sum(abs(float(v['scenario_tm'])-float(v['published_tm'])) for v in rows if both_rows or v['route']=='single')
        bound=z['scores'][k]['same_denominator_bound']
        assert math.isclose(gap/640,bound)
        for group in ('common','all'):
            v=z['scores'][k][group]['mae']
            assert max(map(abs,v['delta']))<=bound
            assert v['lower']+v['higher']==v['columns']
    assert [t['paired'] for t in z['cohort'].values()]==[88,90,91,94,94]*2
    for t in z['cohort'].values():
        assert t['N']==t['paired']+t['missing']
        assert t['loo']['pearson'][0]>0
        assert t['full_range'][0]<0<t['full_range'][1]
    return loo

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    sums=Path('SHA256SUMS.txt')
    if sums.exists():
        for line in sums.read_text('utf8').splitlines():
            digest,filename=line.split('  ')
            assert hashlib.sha256(Path(filename).read_bytes()).hexdigest()==digest,filename
    print('PASS | permutation constraints, bounds, counts. Leave-one-row ranges:')
    for r in review():print(min(r),max(r))
