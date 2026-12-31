from public import *
extra=[b[4],b[6]]
samples=A+B+extra
def groups(bounds):
    # Split the interval graph into components, preserving their forced order.
    out=[]
    for i,(l,u) in sorted(bounds.items(),key=lambda v:v[1]):
        if not out or l>max(bounds[j][1] for j in out[-1]):out.append([])
        out[-1].append(i)
    return out
def allorders(ids,bounds):
    def recur(todo,prior):
        if not todo:yield [];return
        earliest=min(bounds[i][1] for i in todo)
        possible=[i for i in todo if bounds[i][0]<=earliest]
        for size in range(1,len(possible)+1):
            for block in it.combinations(possible,size):
                l=max(bounds[i][0] for i in block)
                h=min(bounds[i][1] for i in block)
                if l>h or h<=prior:continue
                for suffix in recur([i for i in todo if i not in block],max(prior,l)):
                    yield [block]+suffix
    return list(recur(ids,-math.inf))
def orders(variant):
    b={}
    for x in samples:
        d={'printed':0,'round':5,'pm':round(100*x.pm),'both':round(100*x.pm)+5}[variant]
        b[x.key]=(round(x.t*100)-d,round(x.t*100)+d)
    for mix in it.product(*[allorders(ids,b) for ids in groups(b)]):
        blocks=sum(mix,[])
        ranks={key:j for j,g in enumerate(blocks) for key in g}
        yield [x._replace(t=ranks[x.key]) for x in samples],len(blocks)
def gap(u,v,y):
    s=sum(loss(x,z,k)for x,z,k in zip(u,v,y))
    room=sum(abs(x-z) for x,z in zip(u[4:],v[4:]))
    return [(s-room)/6,(s+room)/6]
def loss(x,z,k):return abs(x-k)-abs(z-k)
def eval_order(rows):
    a,q=rows[:8],rows[8:]
    y=[r.y for r in q[:4]]
    v,w,c,h=[pred(a,q,k) for k in ['T','TS','copy','median']]
    z=mae(w,y)
    return [error(a,'TS'),len(set(w[:4])),mae(v,y),z,mae(c,y),mae(v,y)-z,z-mae(c,y),*gap(v,w,y),*gap(w,c,y),*gap(h,w,y)]
def main():
    # Structural and activity readings have no internal ties after rounding boxes.
    sx=sorted(q.s for q in samples)
    assert min(v-u for u,v in zip(sx,sx[1:]))>.1
    cols='tr_radius n_distinct T TS copy T_minus_TS TS_minus_copy T_TS_min T_TS_max TS_copy_min TS_copy_max median_TS_min median_TS_max'
    detail=[];stats=[]
    for k in ['printed','round','pm','both']:
        vals=[]
        for j,(rr,n) in enumerate(orders(k),1):
            t=eval_order(rr)
            detail.append([k,j,len(rr)-n,*t]);vals.append(t)
        for h,v in zip(cols.split(),zip(*vals)):
            stats.append([k,h,len(vals),min(v),max(v)])
    save('uncertainty','scenario number extra_ties '+cols,detail)
    save('uncertainty_summary','scenario measure orders low high',stats)
    print('Feasible temperature orders:',len(detail))
if __name__=='__main__':main()
