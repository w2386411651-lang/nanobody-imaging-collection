"""Optional numerical cross-check. No external access."""
from pathlib import Path
import json
root=Path(__file__).resolve().parent
import numpy as np
from scipy.optimize import minimize,linprog
from itertools import combinations
D=np.loadtxt(root/"reported.csv",delimiter=',',skiprows=1,usecols=(3,4,5,6,7))

def specific(dat,nominal=False):
 Q=dat[:,:4]
 A=dat[:,4]/100
 Z=np.array([list(i*v)+list((1-i)*v) for i in A for v in np.eye(4)])
 M=np.vstack([Z,-Z])
 B=np.r_[Q.flatten(),-Q.flatten()]
 f=linprog(np.eye(9)[8],A_ub=np.c_[M,-np.ones(len(B))],b_ub=B,A_eq=np.array([[1]*4+[0]*5,[0]*4+[1]*4+[0]]),b_eq=[100,100],bounds=[(v,v)for v in Q[0]]+[(0,None)]*5 if nominal else (0,None))
 assert f.success
 return f.fun
q=json.loads((root/'geometry.json').read_text('utf8'))
for g,X in [('V',D[:6]),('G',D[6:])]:
 for j in (0,1):
  assert abs(specific(X,j)-q[g]['reference_fixed'if j else'activity_weight']['error'])<1e-10
for i in range(6):
 value=specific(np.delete(D[:6],i,axis=0))
 assert abs(value-q['V']['leave_one'][str(i+1)]['activity_fixed_lower'])<1e-10
print('PASS 10 numerical optimizations')
