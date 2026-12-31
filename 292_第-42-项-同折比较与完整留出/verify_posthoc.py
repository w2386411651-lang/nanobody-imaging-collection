"""Verify retrospective bounds only. Run separately from certificate.py."""
from sensitivity import *
from certificate import check
assert hashlib.sha256(Path('source/equal.csv').read_bytes()).hexdigest()=='ea3192af4db15272e7319fdc784662e5abbf131cb75473183cd2e6832a1e3f17'
assert len(tie)==85 and tie<=set(pairs) and len(set(miss)&tie)==32
assert set(locked).isdisjoint(tie)
assert not any(i in idx[28]and j in idx[28]for i,j in tie)
assert one_lower.min_cost()==73
assert next(cross.solve(groups[11]),None)is None
assert local_two.cuts(28)[0]==3 and local_two.cuts(33)[0]==1
assert set(twin27.EDGES)=={(i,j)for i,j in E if G[i]==G[j]==27}
assert next(twin27.solutions(3),None)is None
assert 1+4+3+1+6==15
loss={(588,594),(591,593)}
assert loss<=tie
check('two_posthoc',2,15,loss)
print('Retrospective unequal-pair costs verified.')
