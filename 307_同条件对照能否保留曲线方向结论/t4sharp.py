"""Two same-condition conflicts suffice for T4 on each subinterval."""
from cover import *
from sharp import lower
def main():
 assert __debug__
 L=Z;out=[]
 for upper,dp,rp,controls in [
   (5,1100,40,'1B:2B 2C:3C'), (8,1400,40,'1B:2B 1C:2C'),
   (11,1600,75,'1C:2C 2C:3C'),(16,1950,75,'1C:2C 2C:3C'),
   (23,2300,75,'1C:2C 2C:3C'),(40,2900,100,'1C:2C 2C:3C'),(100,3800,100,'1C:2C 2C:3C')]:
  R=F(upper,100);d=F(dp,10000);r=F(rp,100)
  assert L<R and 0<r<=1
  bad={tag:contradiction('T4',tag,d,L) for tag in controls.split()}
  assert len(bad)==2
  w=[fit('T4',j,r,d,R)for j in (1,2,3)]
  out.append(dict(lo=str(L),hi=str(R),d=str(d),r=str(r),excluded=bad,witness=w));L=R
 assert L==1
 data=lower()
 assert [sum(k.startswith(t+'/')for k in data['null'])for t in ('T4','G3a')]==[4,5]
 dump('t4sharp.json',out)
if __name__=='__main__':main()
