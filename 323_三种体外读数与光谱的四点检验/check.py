"""Independent sign test, minimax lower/upper witnesses and synthetic positive controls."""
from pathlib import Path
from itertools import combinations
import json,numpy as np
from spectra import cd,fit
from envelope import boxes
from contrast import report
root=Path(__file__).resolve().parent
L=np.arange(203,251)
d=json.loads((root/'results.json').read_bytes())
assert report()==d['contrast']
S,_=cd(L); M=boxes(L,.4935)
C=np.array([-2,-9,18,-7])/18
assert abs(C@np.ones(4))<1e-10 and abs(C@[205,228,234,250])<1e-10
# Recover a dual inequality without building the optimizer's constraint matrix.
f=d['half'][-1]
v=np.zeros(len(L))
for i,weight in f['dual']:
    assert 0<=i<2*len(v) and weight>=0
    v[i%len(L)]+=weight if i<len(v) else -weight
assert abs(sum(abs(v))-1)<1e-8 and abs(sum(v))<1e-8 and abs(v@L)<1e-7
low,high=M.transpose(2,0,1)
lows=np.where(v[:,None]>0,low,high).T@v
highs=np.where(v[:,None]>0,high,low).T@v
assert min(-highs[0],-highs[1],lows[2])>=f['epsilon_pt']-1e-7
# Show that the threshold can in fact be reached in the relaxed reading boxes.
p,q,c,h,e=f['solution'];w=1-p-q
T=c+h*(L-225)/25
assert min(p,q,w)>0
assert max(w*low[:,2]-p*high[:,0]-q*high[:,1]+T)<=e+1e-8
assert min(w*high[:,2]-p*low[:,0]-q*low[:,1]+T)>=-e-1e-8
# Zero-width central trace fit at one full stroke.
t=d['center'][-1]
a=t['gain']*t['native_weight'];b=t['gain']-a
g,j=t['offset_and_slope_pt']
z=S[:,2]-a*S[:,0]-b*S[:,1]-g-j*(L-225)/25
delta=z/(1+a+b)
assert np.max(abs(delta))<.987
assert np.max(abs(S[:,2]-delta-a*(S[:,0]+delta)-b*(S[:,1]+delta)-g-j*(L-225)/25))<1e-8
# Positive controls: known mixtures, with and without a sloping baseline.
for a,b,c,j in [(.35,.65,0,0),(.8,.3,2.5,-.02),(.2,.8,-3,.04)]:
    y=S.copy();y[:,2]=a*y[:,0]+b*y[:,1]+c+j*L
    r=fit(L,y,'gain_linear')
    assert abs(r['per_trace_pt'])<1e-7
# No equally simple three-position chord with the same tolerance on the integer grid.
bound=0
for i,j,k in combinations(range(len(L)),3):
    beta=(k-j)/(k-i)
    a=low[j]-beta*high[i]-(1-beta)*high[k]
    b=high[j]-beta*low[i]-(1-beta)*low[k]
    bound=max(bound,min(a[0],a[1],-b[2])/2,min(-b[0],-b[1],a[2])/2)
assert 0<bound<.4935
for key,r in json.loads((root/'columns.json').read_bytes()).items():
    for name,z in r.items():
        if None in z:continue
        values=[(a+b)/2-c for a in z[0] for b in z[2] for c in z[1]]
        assert [min(values)-8,max(values)+8]==d['external'][key][name]
print('PASS dual and primal, 3 exact mixtures, 17296 three-point tests, second-study intervals')
