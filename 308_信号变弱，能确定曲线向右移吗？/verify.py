"""Direct witness and worst-case checks. No optimizer or envelope operations."""
from read_cftr import load,Path,F,json,dump
from collections import defaultdict
from math import isfinite
def read(name):return json.loads(Path(name+'.json').read_bytes())
data=load()[0];counts=defaultdict(int)
def inspect(k,idx,doc,r,d,mode,robust=False):
 alpha=F(doc['alpha']);beta=F(doc['beta'])
 if mode=='raw':assert alpha==0
 if mode in ('offset','raw'):assert beta==1
 if mode=='bounded':assert F(1,2)<=beta<=2
 assert beta>0
 vals={};X=[]
 for side in 'BC':
  rows=data[f'{k}_{idx}_{side}']
  span=max(F(x)for a,i,y in rows for x in y)-min(F(x)for a,i,y in rows for x in y)
  for x,i,ys in rows:
   l,h=sorted(map(F,ys))
   if robust:
    e=F(1,2000)
    assert (span-2*e)/8-e>=d*span
   vals[side,i]=(F(x),l-d*span,h+d*span)
 for z,side,i,g,y in doc['points']:
  x,l,h=vals.pop((side,i));z,g,y=map(F,(z,g,y))
  assert l<=y<=h and z==(x if side=='B'else x/r)
  assert g==(y if side=='B'else alpha+beta*y)
  X.append((x,z,g));counts['node']+=1
 assert not vals
 for x,z,g in X:
  for u,v,h in X:
   if z<=v:assert g<=h
   if robust and z<v and x!=u:assert 105*z<95*v
   if robust and z==v:assert x==u
 if robust:
  xs=[x for x,z,g in X if x>0]
  assert max(xs)*95>=min(xs)*105*2*r>=min(xs)*105*2
 counts['curves_paired']+=1

def check():
 for k,docs in read('witness').items():
  for item in docs.values():
   counts['packets']+=1
   for idx,doc in enumerate(item['blocks'],1):
    inspect(k,idx,doc,F(item['r']),F(item['d']),item['mode'])
 for k,doc in read('family').items():
  r=F(doc['r'])
  for idx,s in enumerate(doc['blocks'],1):
   inspect(k,idx,s,r,F(s['d0']),'offset',True)
   counts['robust_pairs']+=1
  if k in ('A_T4','A_T8','A_G3a'):
   assert r>1
   j=doc['block'];i=doc['index'];v=[]
   for side in 'BC':
    rows=data[f'{k}_{j}_{side}']
    assert F(rows[0][0])==0 and F(rows[i][0])>0
    y=[F(z)for _,_,ys in rows for z in ys]
    v.append((min(map(F,rows[i][2])),max(map(F,rows[i][2])),min(map(F,rows[0][2])),max(map(F,rows[0][2])),max(y)-min(y)))
   A,B=v;e=F(1,1000)
   def gap(d,beta):
    return A[0]-A[3]-e-2*d*(A[4]+e)-beta*(B[1]-B[2]+e+2*d*(B[4]+e))
   for d in (F(1,8),F(2136,10000)):
    for beta in (0,2):assert gap(d,beta)>0
   assert gap(F(3,20),F(doc['H']))==gap(F(doc['upperD']),2)==0
   assert F(doc['H'])>F(279,100)
   counts['exclusions']+=1
  else:assert r==1
 assert counts['robust_pairs']==18 and counts['exclusions']==3
 for rec in read('steepness'):
  assert len(rec['inner'])==len(rec['outer'])
  for (a,b),(x,y)in zip(rec['inner'],rec['outer']):
   for i,j in ((a,x),(y,b)):
    if i!=j:assert 0<=F(i)-F(j)<F(1,10**19)
    if 'inf'not in i:counts['log_edges']+=1
 print(dict(counts));dump('verification.json',dict(counts))
if __name__=='__main__':
 assert __debug__;check()
