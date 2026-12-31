"""A direct admissible example for the T8 joint conclusion, H=2 and d=0.30."""
from cover import *
def verify_pair(tags,r,beta,d):
 ab=[nodes('T8',s,d,True)for s in tags]
 a,b=ab
 assert 2*max(a[1][0],b[1][0]/r)<=min(a[-1][0],b[-1][0]/r)
 assert F(1,2)<=beta<=2
 z=sorted(a+[(x/r,beta*l,beta*u,i)for x,l,u,i in b])
 assert independent(z)is None
 return [*tags,str(r),str(beta),[[str(x),str(max(t for y,t,_,_ in z if y<=x))]for x,_,_,_ in z]]
def main():
 assert __debug__
 d=F(3,10);data=[]
 for side in 'BC':
  for x,y in ('12','13','23'):
   beta=F(1,2)if side=='C'and x+y=='23'else O
   data.append(verify_pair((x+side,y+side),O,beta,d))
 for i in '123':data.append(verify_pair((i+'B',i+'C'),F(450),O,d))
 a,b=[nodes('T8',s,d,False)for s in ('2B','2C')]
 assert a[0][3]==57 and a[-1][3]==66
 gap=a[-1][1]-a[0][2];height=b[-1][2]-b[0][1]
 assert gap>2*height>0
 # All six null pairs and three cross-condition pairs have fixed-blank
 # witnesses. A fixed witness can also be expressed with a free intercept.
 out=dict(pinned=data,free_nonright_gap=str(gap-2*height),first_block_null=fit('T8',1,O,d,F(1,2)))
 print(float(gap),float(height),float(gap-2*height))
 dump('t8.json',out)
if __name__=='__main__':main()
