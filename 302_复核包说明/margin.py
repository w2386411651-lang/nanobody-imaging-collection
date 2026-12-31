"""Post hoc margins. Inputs are bracket proposals only. Each is certified independently."""
from cert import *
tests=[('T32','main',[169578,172902,173059]),('P3_9','free',[108772,108772,133884])]
def calculate(P):
 out={}
 for k,style,cases in tests:
  for mode,x in zip(MODES,cases):
   lo=F(x,10**6);hi=F(x+1,10**6)
   m=Model(P[k],style,mode,d=lo);n=Model(P[k],style,mode,d=hi)
   r=n.box(ONE,ONE);assert r
   boxes=cover(m)
   out[k+' '+mode]=dict(reject=lo,accept=hi,exclusion=boxes,s_at_one=r)
   print(k,mode,boxes,flush=True)
 dump('margins',out)
if __name__=='__main__':calculate(get('panels'))
