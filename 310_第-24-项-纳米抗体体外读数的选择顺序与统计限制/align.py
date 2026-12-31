"""Exhaustive pairing counts from a compressed list of experiment-level scores."""
from pathlib import Path
import json,itertools,math,csv
import numpy as np
from fractions import Fraction as F
from scores import source,dump
P=list(itertools.permutations(range(3)))
def build():
 # Each alignment is canonical modulo simultaneous permutation of all columns.
 digits=np.array(list(itertools.product(range(6),repeat=6)),dtype=np.int16)
 ids=np.zeros((len(digits),3),dtype=np.int32)+np.arange(3,dtype=np.int32)
 for d in digits.T:ids=ids*3+np.array(P)[d]
 assert np.array_equal(np.bincount(ids.ravel()),np.full(2187,64))
 return digits,ids
def ranks(v,ids):
 a=np.array(v['one'],dtype=np.int64)[ids]
 b=np.tile([v['plus'],v['minus']],(len(ids),1))
 # signs: +++, ---, -++, +-+, ++-, +--, -+-, --+
 return np.c_[b,a[:,:,0],a[:,:,1]]
def stats(v):
 return dict(zip(map(int,np.unique(v)),map(int,np.unique(v,return_counts=True)[1])))
def signpair(a,b,cut):
 return (a[:,None]+b[None,:]>=cut).astype(int)
def compressed(v):
 z,rep,n=np.unique(np.sort(v,axis=1),axis=0,return_index=True,return_counts=True)
 return z,rep,n
def law(scores):
 digits,ids=build()
 r=[ranks(q,ids)for q in scores.values()]
 A,B=r;cut=int(A[0,0]+B[0,0])
 out={'cut':cut,'order':['+++','---','-++','+-+','++-','+--','-+-','--+']}
 for k,a in zip(scores,r):
  out[k]=dict(as_is=a[0].tolist(),marginal_min=a.min(0).tolist(),marginal_max=a.max(0).tolist(),
     counts=stats((a>=a[0,0]).sum(1)))
 # Paired experiments. Equal sign patterns only. All permitted relabelings of the
 # second triplet merely permute indices within [2:5] and [5:8].
 lo=(A.min(0)+B.min(0)>=cut);hi=(A.max(0)+B.max(0)>=cut)
 assert (lo==hi).all()
 out['paired']=dict(identical_pass_mask=lo.tolist(),count=int(lo.sum()),denominator=8,
    canonical_pairs=len(A)*len(B)*6)
 must=A.min(0)[:,None]+B.min(0)[None,:]>=cut
 may=A.max(0)[:,None]+B.max(0)[None,:]>=cut
 I,J=np.nonzero(must!=may)
 ix=sorted(set(I.tolist()));jx=sorted(set(J.tolist()))
 assert len(I)==len(ix)*len(jx)>0
 x,xindex,n=compressed(A[:,ix]);y,yindex,m=compressed(B[:,jx])
 # Any score at least cut minus the smallest opposite entry is always a pass.
 capx=cut-y.min();capy=cut-x.min()
 x,xindex,n=compressed(np.minimum(A[:,ix],capx))
 y,yindex,m=compressed(np.minimum(B[:,jx],capy))
 counts={};examples={}
 for xv,nx,ir in zip(x,n,xindex):
  rs=(xv[None,:,None]+y[:,None,:]>=cut).sum(axis=(1,2))+must.sum()
  for q in np.unique(rs):
   hit=np.flatnonzero(rs==q)
   counts[int(q)]=counts.get(int(q),0)+int(nx)*int(m[hit].sum())
   if int(q)not in examples:
    jr=yindex[hit[0]]
    t=signpair(A[ir],B[jr],cut)
    assert t.sum()==q
    examples[int(q)]=dict(alignment=[digits[i].tolist() for i in (ir,jr)],
      selections=[ids[i].tolist()for i in (ir,jr)],scores=[A[ir].tolist(),B[jr].tolist()],table=t.tolist())
 assert sum(counts.values())==len(A)*len(B)
 out['independent']=dict(as_is=signpair(A[0],B[0],cut).tolist(),counts=counts,examples=examples,denominator=64,
                         automatic=int(must.sum()),impossible=int((~may).sum()),unresolved=[ix,jx],
                         reduced=[len(x),len(y)],n_pairs=len(A)*len(B))
 return out
if __name__=='__main__':
 q=law(json.loads(Path('score.json').read_bytes()))
 dump('aligned.json',q)
 print(q['G1'],q['G2'],q['paired'])
 print({k:v for k,v in q['independent'].items()if k not in ['as_is','examples']})
