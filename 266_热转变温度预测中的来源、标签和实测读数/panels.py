"""Paired panels B and C. All interval arithmetic uses exact rational numbers."""
from analysis import *
paper=read('source/paired')
coords={(r['panel'],r['row118']):r for r in read('source/geometry')}
visible=[r for r in paper if all(coords[k,r['row118']]['center']for k in 'BC')]
assert (len(visible),len(paper))==(7,9)
def interval(q,stud):
    a,b,k={'center':('center','center',0),'two':('center','center',2),'settings':('cmin','cmax',4),'ink7':('ink0','ink1',2),'ink9':('ink0','ink1',2),'wide':('extreme0','extreme1',11)}[stud]
    def conv(v):return 75-35*(v-F(q['top']))/(F(q['bottom'])-F(q['top']))
    return conv(F(q[b])+k),conv(F(q[a])-k)
def mean(z):
    z=list(z);return sum(z,F())/len(z)
def delta(a,b,y):return abs(a-y)-abs(b-y)
def err(x,q):
    a,b=q
    return max(a-x,x-b,0),max(abs(a-x),abs(b-x))
def interval_delta(a,b,q):
    return tuple(sorted(delta(a,b,t)for t in q))
def center(q):return (q[0]+q[1])/2
def limits(a,b,iv):
    edges=[interval_delta(x,y,t)for x,y,t in zip(a,b,iv)]
    return tuple(mean(k) for k in zip(*edges))
def calibrate(a,b,u,k):
    # A single origin shift for all readings. Endpoints and both predictions are knots.
    knots={-k,k}|{p-t for v in [a,b]for p,t in zip(v,u) if abs(p-t)<=k}
    vals=[mean(delta(z,x,t+s)for z,x,t in zip(a,b,u))for s in knots]
    return min(vals),max(vals)
def changes(a,b,B,C,shared=False):
    width=F(70,963)*2
    if shared:
        knots={-width,width}|{p-t for y in [B,C]for v in [a,b] for p,t in zip(v,y) if abs(p-t)<=width}
        vals=[mean(delta(x,y,c+s)-delta(x,y,t+s)for x,y,c,t in zip(a,b,C,B))for s in knots]
    else:
        vals=[0,0]
        for x,y,c,t in zip(a,b,C,B):
            knots={-width,width}|{p-z for p in [x,y]for z in [c,t] if abs(p-z)<=width}
            q=[delta(x,y,c+s)-delta(x,y,t+s)for s in knots]
            vals[0]+=min(q)/len(a);vals[1]+=max(q)/len(a)
    return min(vals),max(vals)
def concordance(B,C):
    # Is there a strict total order simultaneously feasible in both interval families?
    n=len(B);greater=[0]*n;opposite=0
    for i,j in permutations(range(n),2):
        if B[i][1]<=B[j][0] or C[i][1]<=C[j][0]:greater[j]|=1<<i
        if B[i][1]<B[j][0]and C[j][1]<C[i][0]:opposite+=1
    used=0
    for _ in range(n):
        x=next((j for j in range(n)if not used>>j&1 and greater[j]&~used==0),None)
        if x is None:break
        used|=1<<x
    return opposite,int(used==(1<<n)-1)
def summaries(B,C,s):
    n=len(B);q=[(c[0]-b[1],c[1]-b[0])for b,c in zip(B,C)]
    lo,hi=[mean(v)for v in zip(*q)]
    eps=max(F(),(max(x for x,y in q)-min(y for x,y in q))/2)
    a,b=[mean(j) for j in zip(*(err(F(),v) for v in q))]
    rev,perm=concordance(B,C)
    return [s,n,float(lo),float(hi),float(a),float(b),float(eps),rev,perm]
studies=['center','two','settings','ink7','ink9','wide']
models=[('early','final'),('log','final')]+list(combinations(['NBsTem','TEMPRO','NanoMelt','DeepSTABp'],2))
def run():
    results=[];info=[];shared=[]
    for s in studies:
        d=paper if s in ['ink9','wide']else visible
        B,C=[[interval(coords[k,r['row118']],s)for r in d]for k in 'BC']
        info.append(summaries(B,C,s))
        for first,last in models:
            a,b=[[F(r[k])for r in d] for k in [first,last]]
            L,H=limits(a,b,B);l,h=limits(a,b,C)
            status='positive'if min(l,L)>0 else 'negative'if max(h,H)<0 else 'flip'if H<0<l or h<0<L else 'uncertain'
            results.append([s,len(d),first,last,*map(float,[L,H,l,h,l-H,h-L]),status])
            if s=='center':
                v,w=[[center(q)for q in T]for T in (B,C)]
                half=F(140,963)
                for name,x,y in [('B',v,v),('C',w,w)]:
                    q=calibrate(a,b,x,half)
                    shared.append([first,last,name,*map(float,q)])
                for same in [False,True]:
                    q=changes(a,b,v,w,same)
                    shared.append([first,last,'common_all'if same else 'common_pair',*map(float,q)])
    write('agreement','range n shift_lo shift_hi abs_lo abs_hi min_uniform_residual reversed common_order',info)
    write('contrasts','range n before after B_lo B_hi C_lo C_hi change_lo change_hi result',results)
    write('shared','before after rule lo hi',shared)
if __name__=='__main__':run()
