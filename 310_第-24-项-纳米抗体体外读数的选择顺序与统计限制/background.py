"""Fixed-threshold proof when the intercept is constrained to be nonnegative."""
from verify_widen import read,F,valid,combinations,blocked,json,Path
def main():
 raw=read("source/extra")["E2"]
 y=[(F(x),min(map(F,r)),max(map(F,r)))for x,_,r in raw]
 valid(y[0][0]==0 and y[0][1]<=0<=y[0][2])
 out=[]
 for omit,eps,A,K in [((3,),F('9.3'),F('100.95'),F('6.61')),((4,5),F('3.9'),F('98.64'),F('17.45'))]:
  for i,(x,l,u) in enumerate(y):
   if i not in omit:valid(l-eps<=A*x/(x+K)<=u+eps)
  # Every four-point direction involving x=0 has negative coefficient there.
  # Hence f(0)>=0 gives the same upper bound on w.f as fixing it at 0.
  vec=[(x,l-eps,u+eps) if x else (x,F(0),F(0))for x,l,u in y]
  checked=[]
  for alt in combinations(range(8),len(omit)):
   if alt==omit:continue
   ix=[0]+[i for i in range(1,8)if i not in alt]
   nodes=blocked(vec,ix,F(0));valid(nodes is not None)
   checked.append(dict(other=alt,conflict=nodes))
  out.append(dict(omit=omit,allowance=str(eps),amplitude=str(A),K=str(K),excluded=checked))
 for i,(x,l,u)in enumerate(y):
  if i not in [4,6,7]:valid(l<=F('2.9')*x+F('.9')*x/(x+F('.01'))<=u)
 print([len(t['excluded'])for t in out])
 Path('background.json').write_bytes((json.dumps(out,indent=1)+'\n').encode())
if __name__=='__main__':main()
