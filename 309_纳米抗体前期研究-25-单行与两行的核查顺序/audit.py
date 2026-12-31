"""Check every retained row, dual polynomial, parameter-domain exclusion and path.
Only stdlib. Does not use any optimization routines."""
from cert import read,require,rational,Series,numerator,nonnegative,vector,Invalid
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
from pathlib import Path
from copy import deepcopy
import sys,json
def data(tag):
 label,mode=tag.split('_')
 raw=read('source/'+dict(main='cftr',extra='cftr',old='earlier').get(label,label)+'.json')
 if label=='main':raw={k:q for k,q in raw.items()if k[0]=='A'}
 if label=='extra':raw={k:q for k,q in raw.items()if k[0]=='F'or(k[0]=='S'and k[-1]=='C')}
 if label=='old':raw={k:q for k,q in raw.items()if k.startswith(('SPR_','BLI_','S10_'))}
 if label=='repo':
  for rr in raw.values():
   for row in rr:row[2]=[str(F(929479610268114,10**12)-rational(a))for a in row[2]]
 out={}
 for key,rows in raw.items():
  allvals=[];vals=[]
  for t,r,a in rows:
   obs=[rational(v)for v in a if v is not None];allvals.extend(obs)
   if mode=='mean':obs=[sum(obs)/len(obs)]
   vals.append((rational(t),min(obs),max(obs)))
  out[key]=vals,max(allvals)-min(allvals)
 return out
def positive_case(series,e,q):
 require(rational(q['base'])>=0,'negative intercept')
 w=vector(q['weights'])
 if e==0:return
 require(len(w)==series.n and sum(w)>=0 and any(w),'invalid restricted weights')
 require(sum(t*x for t,x in zip(w,series.x))>=0,'slope')
 require(sum(max(t*a,t*b)+abs(t)*e for t,a,b in zip(w,series.l,series.u))<=0,'weak bound')
 require(nonnegative(numerator(series.x,w)),'polynomial')
def checksub(rows,omit,sub,span,mode):
 data={k:[str(r[j])for i,r in enumerate(rows)if i not in omit]for j,k in enumerate('xlu')}
 v=Series(data)
 require(set(sub)==({'mix','single'}if mode=='raw'else {'mix'}),'model keys')
 pairs={};worst=F(0)
 for m in ('mix','single')if mode=='raw'else ('mix',):
  q=sub[m];lo=rational(q['lo']);hi=rational(q['hi'])
  require(F(0)<=lo<=hi and hi>=v.concave,'bounds out of order')
  v.upper(m,q,hi)
  if m=='single':v.single_lower(lo,pairs['mix'][0])
  elif mode=='base':positive_case(v,lo,q)
  else:v.dual(lo,q)
  pairs[m]=(lo,hi)
  worst=max(worst,(hi-lo)/span if span else hi-lo)
 return pairs,worst
def verify_paths(entries,m,claim,span):
 e={s:a[m]for s,a in entries.items()}
 def bd(keys):return [min(e[k][j]for k in keys)for j in range(2)]
 def candidates(n):
  ids=[k for k in e if len(k)==n];p=bd(ids)
  return p,[k for k in ids if e[k][0]<=p[1]]
 p,A=candidates(1);q,B=candidates(2)
 require([tuple(a)for a in claim['first']]==A and [tuple(a)for a in claim['pair']]==B,'selection')
 for t,y in [('base',e[()]),('one',p),('two',q)]:require(vector(claim[t])==list(y),'minima')
 require(rational(claim['span'])==span,'span')
 costs=[bd([k for k in e if i in k and len(k)==2])for i, in A]
 L=min(x[0]for x in costs);U=max(x[1]for x in costs)
 require(vector(claim['lock'])==[L,U],'locked bounds')
 H=[min(max(F(0),e[(i,)][j]-p[1-j],e[S][j]-q[1-j])for S in e if len(S)==2 for i in S) for j in range(2)]
 pen=[max(F(0),L-q[1]),max(F(0),U-q[0])]
 state=claim['status']
 if state=='split':require(H[0]>0 and pen[0]>0 and not any(a[0]in b for a in A for b in B),'split fail')
 elif state=='nested':
  certified=(all(all(i in b for b in B)for i, in A)
    or all(any(i in b and e[b][1]<=q[0]for b in B)for i, in A)
    or any(e[(i,)][1]<=p[0]and all(i in b for b in B)for i, in A)
    or H[1]==0)
  require(certified and H[0]==pen[0]==0,'nested fail')
  H=pen=[F(0),F(0)]
 else:require(state=='open'and H[0]==0,'invalid undecided')
 require(vector(claim['H'])==H and vector(claim['penalty'])==pen,'regret bound mismatch')
def run(tag,claims):
 src=data(tag);proof=read('proof/'+tag+'.json');mode=tag.split('_')[1]
 require(src.keys()==proof.keys()==claims.keys(),'series')
 worst=F(0);counts=Counter();n=0;bad=[]
 for k,(rows,span)in src.items():
  entry=proof[k];v={}
  keys=[s for d in (0,1,2)for s in combinations(range(len(rows)),d)]
  require(len(entry)==len(keys),'subset inventory')
  for s in keys:
   item=entry[','.join(map(str,s))]
   try:
    v[s],width=checksub(rows,s,item,span,mode)
    worst=max(worst,width);n+=1
   except (ValueError,TypeError,AssertionError)as exc:
    bad.append((k,s,str(exc)))
  if len(v)==len(keys):
   require(v[()].keys()==claims[k].keys(),'claim models')
   for m in claims[k]:
    verify_paths(v,m,claims[k][m],span);counts[m+'_'+claims[k][m]['status']]+=1
 print(tag,n,'errors',len(bad),bad[:3],float(worst),counts,flush=True)
 require(not bad,'rejected certificate')
 require(worst<F(1,10**6),'resolution target')
 return dict(series=len(src),subsets=n,models=n*(1+(mode=='raw')),worst_width_fraction_of_span=float(worst),counts=dict(counts))
if __name__=='__main__':
 c=read('estimates.json');require(set(c)=={'main_raw','main_base','main_mean','old_raw','extra_raw','journal_raw','shen_raw','repo_raw'},'inventory')
 out={tag:run(tag,c[tag])for tag in sys.argv[1:]or sorted(c)}
 if not sys.argv[1:]:Path('audit.json').write_bytes((json.dumps(out,indent=1)+'\n').encode())
