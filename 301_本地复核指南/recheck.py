"""Direct certificate checks on X8, without SciPy or NumPy. Run after extraction."""
from limits import *
from pair import basic
from external import extract
from hashlib import sha256
def check():
 assert __debug__
 extract();p=get('external')['X8']
 for h in [1,2]:
  z=get("bounds")[str(h)];q=Oracle(p,h)
  assert uniqueness(q)[:2]==z['unique'][:2]
  labels,V=orders(q);assert len(labels)==7776
  for s,pr,fr in zip([-1,1],z['all_permutations'],z['all_completions']):
   a=discrete_proof(q,V,labels,s,F(pr['lo']))
   assert a['order']==pr['order'] and a['hi']==F(pr['hi'])
   b=sharp(q,s,F(fr['lo']),fr)
   assert b['hi']==F(fr['hi']) and b['inner']==F(fr['inner'])and b['outer']==F(fr['outer'])
  assert positive(q,F(z['all_completions'][0]['lo']),F(z['all_completions'][1]['hi']))==z['positive_blocks']
  print('verified all K and all completions, h',h)
  for v in get('examples'):
   if v['group']!='X8'or v['h']!=h:continue
   for label in ['file','moved','common']:
    d=root(p,h,v['swap']if label=='moved'else None,label=='common')
    assert all(d[k]==F(v[label][k])for k in ['lo','hi'])
 for pre in ['','external_']:
  for w in get(pre+'matrices'):
   v=getdec[w['key']];A=w['A'];M=w['M'];n=len(A)
   code,proof=basic(M,A)
   if code!='pending':assert v['choice']==code
   else:
    info=v['proof'];s=info['sign'];d=info['diag']
    assert s in [-1,1] and v['choice']==('right'if s==1 else'left')
    assert s*M+sum(d)+n*n+1<0 and posdef([[int(i==j)*d[i]-s*A[i][j]for j in range(n)]for i in range(n)])
 print('verified signs given the stored candidate matrices')
if __name__=='__main__':getdec=get('decisions');check()
