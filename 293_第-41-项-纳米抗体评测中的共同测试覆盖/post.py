"""Post hoc analyses; no split changes. No historical predictions applied to proposed folds."""
from history import *
def run():
 for name,h in zip(['folds','protected','relaxed'],['47d27377c38fa5f534e67bdb43d3bd48cef008987b911a8100914b76c9f7be0a','c577437c5c0ecadaae83ca636d246cf1e96b4785aae0d782ffef0448bd740af2','59907c96c7df19a1ed21f8480a892d40b1be323558b49d00b7d75a41817682b5']):
  assert hashlib.sha256(Path(name+'.csv').read_bytes()).hexdigest()==h.replace(' ','')
 z=load_inputs();Y=z['Y']
 old=load()[0]
 new=[tuple(int(r[k])for k in ['new1','new2','new3'])for r in read('folds')]
 f=[old,new,*[[tuple(int(r[k])for k in 'abc')for r in read(t)] for t in ['protected','relaxed']]]
 data=[];keys={}
 for u,((doi,m),a)in enumerate(papers(),1):
  pairs=[(i,j)for i,j in combinations(a,2) if Y[i]!=Y[j]]
  keys[u]=doi
  data.append([u,len(pairs),*[sum(any(x==y for x,y in zip(w[i],w[j]))for i,j in pairs)for w in f]])
 write('different','block pairs original blind protected relaxed',data)
 for k in range(2,6):
  v=[Q(x[k],x[1])for x in data if x[1]]
  print(k,sum(x[k]for x in data),min(v),float(mean(v)),v.count(0),'worse',[x[0]for x in data if x[k]<x[2]],'below 1/2',[x[0]for x in data if 2*x[k]<x[1]])
 R=read('within');n=len(R)
 assert len(set(keys[int(r['block'])]for r in R))==n==44
 N=z['names'][:56]
 a=np.array([[float(r[t])for t in N]for r in R])
 w=np.random.default_rng(412026).multinomial(n,[1/n]*n,size=10000)
 b=w@a/n
 cutoff=np.sort(b,axis=1)[:,-5]
 table=[]
 for i,t in enumerate(N):
  low,high=np.quantile(b[:,i],[.025,.975]);v=b[:,i]-cutoff
  table.append([t,a[:,i].mean(),low,high,np.mean(v>=-1e-12),np.mean(v>1e-12)])
 write('resampling','model mean p025 p975 top5_including_ties strict_above_fifth',table)
 for t in sorted(table,key=lambda x:-x[1])[:6]:print(t)
 diff=b[:,N.index('huber/esm1b')]-b[:,N.index('SVR/vhse')]
 print('first minus second',np.quantile(diff,[.025,.975]),'ties on 5/6',np.sum(np.abs(np.sort(b)[:,-6]-cutoff)<=1e-12))
if __name__=='__main__':run()
