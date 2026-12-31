"""Integer generating functions for observed and counterfactual absolute error totals."""
from analysis import read,save
from math import comb,prod
from decimal import Decimal
from collections import Counter
R=read('source/editions')
def cents(x):
 v=Decimal(x)*100
 assert v==int(v)
 return int(v)
def err(r,k):return abs(cents(r['actual'])-cents(r[k]))
N='NBsTem';T='TEMPRO';P='DeepSTABp'
def dist(values,k):
 # Coefficient of y^k in product(1 + y x^(v-min(v))). x = 2**64.
 # C(131,13) < x, hence no carry between degrees for any retained order.
 if k==0:return {0:1}
 assert 0<k<=13 and k<=len(values)<=131 and comb(131,13)<2**64
 lo=min(values)
 p=[1]+[0]*k
 for j,v in enumerate(values,1):
  off=(v-lo)*64
  for a in range(min(k,j),0,-1):p[a]+=p[a-1]<<off
 n=(p[k].bit_length()+63)//64
 q=p[k].to_bytes(8*n,'little')
 out={i+lo*k:t for i in range(n) if (t:=int.from_bytes(q[i*8:i*8+8],'little'))}
 assert sum(out.values())==comb(len(values),k)
 return out
def tails(a,b,cut):
 vals=sorted(b,reverse=True)
 i=total=ge=eq=0
 for v in sorted(a):
  while i<len(vals)and vals[i]+v>=cut:
   total+=b[vals[i]];i+=1
  ge+=a[v]*total
  eq+=a[v]*b.get(cut-v,0)
 return ge,eq

def convolution(a,b):
 if len(a)==1:
  (k,w),=a.items()
  return {k+t:w*v for t,v in b.items()}
 if len(b)==1:return convolution(b,a)
 def integer(d):
  offset=min(d)
  buf=bytearray((max(d)-offset+1)*8)
  for i,v in d.items():buf[8*(i-offset):8*(i-offset+1)]=v.to_bytes(8,'little')
  return offset,int.from_bytes(buf,'little')
 u,h=integer(a);v,t=integer(b)
 q=h*t;size=(q.bit_length()+63)//64
 data=q.to_bytes(size*8,'little')
 ans={i+u+v:z for i in range(size)if(z:=int.from_bytes(data[i*8:i*8+8],'little'))}
 assert sum(ans.values())==sum(a.values())*sum(b.values())
 return ans
def two(slots):
 while len(slots)>2:
  slots.sort(key=len,reverse=True)
  slots.append(convolution(slots.pop(),slots.pop()))
 if len(slots)==1:slots.append({0:1})
 return slots
vals=[cents(r['actual']) for r in R]
ranks={v:sum((x<v)+(x<=v)for x in vals)for v in set(vals)}

def comparisons():
 for m,l in [(N,''),(T,''),(P,''),(N,T),(N,P)]:
  d=[err(r,m)-(err(r,l)if l else 0) for r in R]
  obs=sum(v for v,r in zip(d,R)if not r['row118'])
  for how in ('all','equal_count','joint','joint_fixed33','q3','q5','q10','joint_q3','joint_q5','joint_q10','catalog','catalog_q3','catalog_q5','catalog_q10'):
   cells={}
   for v,r in zip(d,R):
    if how=='joint_fixed33' and r['article']:
     assert r['row118']
     continue
    key=0 if how=='all' else err(r,N)==0 if how=='equal_count' else (err(r,N)==0,r['catalog_flag'])
    if how.startswith('catalog'):key=r['catalog_flag']
    if how.startswith(('q','joint_q','catalog_q')):
     k=int(how.split('q')[-1])
     rank=k*ranks[cents(r['actual'])]//(2*len(R))
     key=(key,rank)if '_'in how else rank
    if key not in cells:cells[key]=[[],0]
    cells[key][0].append(v);cells[key][1]+=int(not r['row118'])
   ways=prod(comb(len(z),k)for z,k in cells.values())
   slots=[dist(z,k)for z,k in cells.values()if k]
   slots=two(slots)
   assert len(slots)==2
   ge,eq=tails(*slots,obs)
   assert 0<eq<=ge<=ways
   # Change in per-row loss or loss gap, after minus before.
   diff=(sum(d)-obs)/11800-sum(d)/13100
   yield how,m,l or '-',obs,obs/1300,diff,ways,ge,eq,ge/ways,(ways-ge+eq)/ways
def run():save('counts','universe model minus sum_centidegrees mean_drop change_MAE all ge eq fraction_ge fraction_le',comparisons())
if __name__=='__main__':
 run();print('Done. Integer counts written to counts.csv')
