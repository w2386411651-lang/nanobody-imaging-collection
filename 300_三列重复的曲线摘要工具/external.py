"""Separate workbook, converted abscissae as declared in external_plan.md."""
from reader import *
from decimal import Decimal,localcontext
from hashlib import md5
HASH['28507']='db86f488a8ba0c16fbeedabcd0bb06e4b7991eede28c763fca094feae219c4c6'
def extract():
 file=next(Path('source').glob('*_28507_*xlsx'))
 assert md5(file.read_bytes()).hexdigest()=='46f629005add9d256a8f630d6f5cd592'
 out={}
 for j,(s,start,end)in enumerate([('3d',6,12),('3f',6,10),('4b',6,13),('4b',24,29),('4f',6,14),('4f',26,33),('4g',6,12),('4g',25,30),('7d',6,15)]):
  sh='Figure '+s
  data,formula=sheet('28507',sh)
  a,cols=('B','CDE')if s in ('4g','7d')else('C','DEF')
  sign=1 if s=='7d'else -1
  vals=[];logvals={}
  for i in range(start,end+1):
   ell=data[a+str(i)]
   assert isinstance(ell,F)
   with localcontext()as ctx:
    ctx.prec=55
    num=Decimal(10)**(9+Decimal(ell.numerator)/Decimal(ell.denominator))
    x=F(format(num,'.13e'))
   y=[sign*data[c+str(i)]for c in cols];assert all(isinstance(v,F)for v in y)
   vals.append((x,i,y));logvals[i]=ell
  assert len(set(v[0]for v in vals))==len(vals)
  out['X'+str(j+1)]=dict(book='28507',kind='external',sheet=sh,xcol=a,columns=list(cols),sign=sign,axis='log10M_to_nM',logx=logvals,rows=sorted(vals))
 assert len(out)==9
 dump('external',out)
if __name__=='__main__':extract()
