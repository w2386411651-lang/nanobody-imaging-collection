"""Exhaustive small integer instances. No measurements are generated or combined with study data."""
from rank_bounds import thresholds
from radius import parts,formula,D,Q,itertools
def run():
 p=('X',0);keys=tuple('abc')
 n=0;changes=0
 for box in itertools.product(tuple(itertools.combinations_with_replacement(range(3),2)),repeat=3):
  D[p]={k:(Q(a),Q(b))for k,(a,b)in zip(keys,box)}
  for e in [0,1]:
   all_y=list(itertools.product(*(range(a-e,b+e+1)for a,b in box)))
   def loss(y,o):return max(0,y[o[1]]-y[o[0]],y[o[2]]-y[o[0]],y[o[2]]-y[o[1]])
   base=[loss(y,(0,1,2))for y in all_y]
   for o in itertools.permutations(range(3)):
    m,edges=parts((p,),tuple(keys[k]for k in o),keys)
    exact=formula(m,edges,Q(e))
    brute=max(loss(y,o)-w for y,w in zip(all_y,base))
    assert exact==brute
    n+=1;changes+=int(exact>0)
 assert thresholds([dict(a=(0,0),b=(10,10))],'ab','ba')==(5,0)
 assert thresholds([dict(a=(0,0),b=(10,10))],'ba','ab')==(5,5)
 assert thresholds([dict(a=(0,0),b=(10,10))],'ab','ab')==(0,None)
 from rank_bounds import difference_bounds
 t=[dict(a=(0,0),b=(3,3)),dict(a=(15,15),b=(0,0))]
 assert thresholds(t,'ab','ba')==thresholds(t[::-1],'ab','ba')==(3,3)
 assert difference_bounds(t,'ab','ba',2)==(-Q(19,2),-Q(2))
 del D[p]
 assert n==2592
 print(n,'grid comparisons,',changes,'positive, all matched')
if __name__=='__main__':run()
