"""All summaries are paired within object and condition. Standard library."""
from analysis import *
from random import Random
def interval(v):
    n=len(v);w=sorted(v);return w[(n+39)//40-1],w[(39*n+39)//40-1]
def prep():
    C=read('source/coverage');P=read('source/choices');D=defaultdict(dict)
    Q=defaultdict(dict)
    for r in C:D[r['sample'],r['id']][r['method']]=r
    for r in P:Q[r['sample'],r['id'],r['window'],r['rule']][r['method']]=r
    return D,Q
def totals():
    D,P=prep();stats=[];tally=[];choice=[];combined=[];paired=[];boots=[]
    diff=lambda u,key:100*(float(u['G5M'][key])-float(u['GA'][key]))
    for j,s in enumerate(batches):
        ids=[i for k,i in D if k==s];V=[D[s,i]for i in ids]
        for mode in ['all','both','equal','fewer_A','more_A']:
            def fit(r):
                x=r['GA'];a,b=int(x['GA']),int(x['G5M'])
                return {'all':True,'both':min(a,b)>0,'equal':a==b,'fewer_A':a<b,'more_A':a>b}[mode]
            S=[t for t in V if fit(t)]
            for t in ['raw','even']:
                for col in ['2','3','4','5','7p5','10','area','early','turned','frame','part1','part2','part3']:
                    k=t+'_'+col
                    v=[diff(u,k)for u in S]
                    a,b=[avg(float(u[z][k])*100 for u in S)for z in algs]
                    stats.append([s,mode,t,col,len(v),a,b,avg(v),float(median(v)),sum(x>1e-8 for x in v),sum(x< -1e-8 for x in v)])
        for part in ['late','last']:
            for rule in ['all','uniform','n','input','middle','oracle']:
                if part=='late' and rule=='middle':continue
                U=[P[s,i,part,rule]for i in ids]
                a,b=[avg(float(u[z]['score'])*100 for u in U)for z in algs]
                v=[diff(u,'score')for u in U]
                lo=100*avg(float(u['G5M']['lower'])-float(u['GA']['upper'])for u in U)
                hi=100*avg(float(u['G5M']['upper'])-float(u['GA']['lower'])for u in U)
                choice.append([s,part,rule,len(U),a,b,b-a,lo,hi,sum(x>1e-8 for x in v),sum(x< -1e-8 for x in v),sum(int(x['tied'])>1 for u in U for x in u.values())])
        Y=defaultdict(list)
        for i,u in zip(ids,V):
            x=u['GA'];gap=diff(u,'even_5')
            y={part+'_'+r:diff(P[s,i,part,r],'score')for part in ['late','last']for r in ['all','uniform','input','n','middle']if part!='late' or r!='middle'}
            assert abs(y['late_uniform']-gap)<1e-8
            y['input_shift']=y['late_input']-gap
            y['n_shift']=y['late_n']-gap
            y['middle_shift']=y['last_middle']-y['last_uniform']
            y['net_turn']=gap-diff(u,'even_turned')
            y['net_change']=gap-diff(u,'even_early')
            y['area']=diff(u,'even_area')
            for k,z in y.items():Y[k].append(z)
            paired.append([s,i,x['GA'],x['G5M'],x['input'],x['late'],x['k'],*y.values()])
        keys=list(Y);n=len(ids)
        # Same resampling index vector across all within-condition contrasts.
        seed=Random(761231+j);reps=4000;z=[[] for k in keys]
        for rep in range(reps):
            ix=seed.choices(range(n),k=n)
            for t,v in enumerate(Y.values()):z[t].append(sum(map(v.__getitem__,ix))/n)
        for k,b in zip(keys,z):
            v=Y[k];lo,hi=interval(b)
            boots.append([s,k,n,avg(v),lo,hi,reps,min((sum(v)-x)/(n-1)for x in v),max((sum(v)-x)/(n-1)for x in v)])
    write('summary','sample subset counts measure N A B diff median positive negative',stats)
    write('selection','sample window rule N A B diff low high positive negative ties',choice)
    write('object','sample id GA G5M early late k '+' '.join(keys),paired)
    write('uncertainty','sample contrast N mean p025 p975 resamples leave_min leave_max',boots)

def secondary():
    KW={(r['sample'],r['id'],r['method'],float(r['width'])):float(r['score'])for r in read('source/weighted')}
    data=[];kout=[];mstats=[]
    K=read('source/kernel');M=read('source/moment');T=read('source/reverse');W=read('source/weight')
    for s in batches:
        for w in [2.5,5,10]:
            v=[r for r in K if r['sample']==s and float(r['width'])==w]
            a,b,c,d,e,f=[avg(float(x[k])for x in v)for k in ('A','B','EA','EB','empirical','center')]
            p,q=[avg(KW[s,x['id'],z,w]for x in v)for z in algs]
            kout.append([s,w,len(v),a,b,b-a,c,d,d-c,p,q,q-p,e,f,sum(float(r['empirical'])>max(float(r['A']),float(r['B']))for r in v)])
        for a in algs:
            key=lambda r:r['sample']==s and r['method']==a
            U=[r for r in T if key(r)and int(r['count'])]
            Q=[r for r in M if key(r)]
            G=[r for r in W if key(r)]
            stats=[avg(int(q[k])/int(q['count'])for q in U)*100 for k in ['supported','twice','thrice']]
            data.append([s,a,len(Q),len(U),sum(int(q['count'])for q in U),sum(q['all_parts']=='1'for q in U),*stats])
            residual=[abs(float(q['frame'])*int(q['weight'])-round(float(q['frame'])*int(q['weight']))) for q in G]
            mstats.append([s,a,len(G),sum(int(q['sums'])>int(q['input'])for q in Q),max(int(q['sums'])-int(q['input'])for q in Q),max(residual),sum(u>0.2 for u in residual),*[sum(int(q[k])for q in Q)for k in ['frame_out','var_out','sample_var_out']]])
    write('support','sample method N nonempty points three_windows one two three',data)
    write('distribution','sample width N A B diff EA EB even WA WB weighted cloud center cloud_wins',kout)
    write('moments','sample method points excess max_extra max_fraction over_point2 outside pop_var sample_var',mstats)
if __name__=='__main__':totals();secondary()
