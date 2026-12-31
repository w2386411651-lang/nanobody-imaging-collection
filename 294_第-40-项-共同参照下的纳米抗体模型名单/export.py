from prepare import *
def do(K,mode,info,front):
 pairs=build(K,mode,info)
 order=[int(i)for i in (-weights(K,pairs).mean(0)).argsort(kind='stable')]
 costs=[front[K,mode,i] for i in range(K+1)]
 keys=[()]+[(x,)for x in range(K)]+list(itertools.combinations(range(K),2))
 with open('tmp/'+mode+str(K)+'.coef','w',encoding='ascii')as f:
  print(K,len(pairs),file=f);print(*order,file=f);print(*costs,file=f)
  for i,j,h in pairs:print(*(h.get(k,0)for k in keys),file=f)
if __name__=='__main__':
 audit()
 front={(int(r['K']),r['mode'],int(r['budget'])):int(r['maximum'])for r in csv.DictReader(open('frontier.csv',encoding='utf-8-sig'))if r['budget']!='all'}
 for K in [47,53]:
  info=make(K)
  for mode in ['rho','gap','mae']:do(K,mode,info,front)
