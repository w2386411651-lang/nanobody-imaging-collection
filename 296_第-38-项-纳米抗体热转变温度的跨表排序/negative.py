from verify import *
from copy import deepcopy
def fail(p):
 try:check(record,p)
 except AssertionError:return
 raise RuntimeError('invalid proof passed')
p=read('proofs/local_1_62.9.json')
record=next(x for x in records if x['id']==p['id']and x['w']==p['w'])
check(record,p)
q=deepcopy(p);q['parts'].pop(0);fail(q)
q=deepcopy(p);q['parts'][0][2]=[];fail(q)
q=deepcopy(p);q['witness']['coef'][0]+=1;fail(q)
q=deepcopy(p);q['witness']['k']=D('2.1');fail(q)
q=deepcopy(p);q['parts'][0][2][0][1]=D('-0.00001');fail(q)
print('Rejected 5 altered signal proofs')
