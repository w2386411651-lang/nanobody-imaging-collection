"""Cross-check all result tables against the frozen local run."""
from bounds import *
from direct import refit
def validate():
    files='plan.md source/inputs.csv limits.csv thresholds.csv width.csv coverage.csv observed_range.csv'.split()
    hashes="""CBBE4D4391A5217A96DBF3849DB2FBFF0C358199FAA0A85ECE344DD66FF95F53
6DDFE94CD94BE54754B723C3C8D81FBF0A27C13F1CAF80570D6BEC60BE112443
039429FF068562221AEF490BFBF797BC40A5784568A6422B410EA3C68EDDC83E
9C7E5C034DA601BC9689D99D4524A755C4BE94D93E5896EB205F228BBBABF669
A1ABABC9926DA52A8E694640C8118C2D1134B6138A60360EC8BBCC4F3F016587
538D0533F6A21D5E47D4E754E707B424E741D86C3160A3E449F23C6546D9976A
7F185C8B47DE66BD14918CF6C04CCEC1FB84B8A7CFC7905EA9C8470DD945B125""".split()
    for name,h in zip(files,hashes,strict=True):
        assert sha256(Path(name).read_bytes()).hexdigest().upper()==h,name
    a=read('source/inputs.csv')
    assert [sum(int(v[k]) for v in a)for k in ('seen','missing')]==[88,191]
    z=read('limits.csv')
    assert len(z)==99 and sum(int(v['interior'])for v in z)==20
    assert all(r['gap']=='0'for r in z)
    assert 5596==sum(int(r['papers'])*2 for r in z)
    assert all(F(r['slope_min'])>0 and F(r['delta_min'])<0<F(r['delta_max']) for r in z
        if r['radius']=='3'and int(r['papers'])>=30)
    a=sorted(y for r,y in zip(a,data('paired')[1]) if not int(r['missing']))
    assert len(a)==14
    assert min(a[i+6]-a[i] for i in range(8))==F(32,3)
    assert sum(73<=y<=F(241,3)for y in a)==6
    assert sum(62<=y<=68 for y in a)==1
    # Independent analytic negative control: exactly linear response in all folds
    x,v,b,u,lam,K,Q=config('primary',65)
    y=[z-3 for z in x]
    base,line=refit(x,y,-lam*dot(u,u)**2)
    assert F(line)==0 and F(base)>0 and q(Q,y)==-lam*dot(u,u)**2
    assert refit(x,[F(70)]*len(x),F(0))==('0.00000000',)*2
    print('PASS: 99 ranges, 20 interior minima, 5596 refit folds for endpoints, 4 widths, 7 frozen hashes.')
if __name__=='__main__':validate()
