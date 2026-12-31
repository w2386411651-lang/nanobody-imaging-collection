"""Witness construction for the weakest shared signal. No fitted dose law."""
from graph import *
def amplitude(k,s):
 a=nodes(k,s,Z,False)
 return max(t[2]for t in a)-min(t[1]for t in a)
def blank(k,s):
 q=nodes(k,s,Z,False)[0];return (q[1]+q[2])/2
def ctrl_ok(k,d,H):
 return [e for e in CTRL if pinned(k,e,O,d,1/H)]
def T8(d,H,flat,r=F(450)):
 k='T8'
 edges=BASE+ctrl_ok(k,d,H)
 ids,pred=graph(k,r,edges)
 rows=bounds(k,d)
 a=ids.index(('2B',1));b=ids.index(('2C',len(rows['2C'])-1))
 assert pred[b]&(1<<a)
 S={s:(H if s=='2C'else O)for s in V}
 y=[max(Z,rows[s][j][1])*S[s]for s,j in ids]
 if not flat:y[b]=rows['2C'][-1][2]*H
 if flat:
  # One extra constraint: transformed terminal C value <= first positive B value.
  for i in range(len(pred)):
   if pred[i]&(1<<a):pred[i]|=pred[b]
 out={s:[]for s in V}
 for i,(s,j)in enumerate(ids):
  v=max(y[q]for q in range(len(ids))if pred[i]&(1<<q))/S[s]
  assert rows[s][j][1]<=v<=rows[s][j][2],(s,j,float(v),float(rows[s][j][2]))
  out[s].append(str(v))
 assert (F(out['2B'][1])==H*F(out['2C'][-1])if flat else F(out['2B'][1])==0)
 return dict(scales={s:str(z)for s,z in S.items()},ys=out)
