"""Two synthetic series with exact witnesses, one inside and one outside the mixture class."""
import solve,json
from verify import audit
from fractions import Fraction as F
import itertools
six=json.loads(solve.Path('six.json').read_bytes())
x=[F(z)for z in six['x']]
f=[t/(1+t)+t/(5+t)for t in x]
def series(y):return dict(x=list(map(str,x)),l=list(map(str,y)),u=list(map(str,y)))
data={'known_mixture':series(f),'outside':series(six['y'])}
R={k:solve.solve(d)for k,d in data.items()}
for k,err in [('known_mixture','0'),('outside',six['delta'])]:
 r=R[k]
 # Compare generator output to exact constructed targets before replacing with sharper certificates.
 assert F(r['mix']['lo'])<=F(err)<=F(r['mix']['hi'])
 assert F(r['mix']['hi'])-F(r['mix']['lo'])<F(1,10**6)
 assert F(r['single']['lo'])>F(err)
 r['mix']=dict(lo=err,hi=err,weights=[]if not F(err)else six['w'],base='0',terms=[['1','1'],['5','1']])
 assert F(r['concave']['exact'])==0
report=audit(data,R,F(1,10**6))
assert report['status']=='PASS',report
print(report['status'],[(k,float(F(r['single']['lo'])))for k,r in R.items()])
solve.dump('challenge.json',dict(source=data,results=R))
