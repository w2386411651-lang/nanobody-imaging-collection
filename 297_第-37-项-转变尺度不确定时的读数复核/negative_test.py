"""Local corruption tests. All mutations are in memory."""
import sys,copy
from decimal import Decimal as D
import certify as C
def bad(a,p):
 try:C.check(a,p)
 except AssertionError:return
 raise AssertionError('Verifier accepted a deliberately invalid case')
def run():
 a=C.records[35]
 p=C.read('final/full36.json')
 C.check(a,p)
 for j in range(6):
  v=copy.deepcopy(p);s=v['sides'][0]
  if j==0:s['parts'].pop(0)
  if j==1:s['parts'][0][3][0][1]=D(-1)
  if j==2:s['inner']['coef'][0]=D(10000)
  if j==3:s['inner']['k']=D('0.4999')
  if j==4:
   for item in s['parts'][0][3]:item[1]=D(0);item[2]=D(0)
  if j==5:s['outer']=s['inner']['m']+D('.01')
  bad(a,v)
 print('All six altered examples rejected. Originals unchanged.')
if __name__=='__main__':run()
