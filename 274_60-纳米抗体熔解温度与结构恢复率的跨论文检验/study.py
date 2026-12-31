"""Study means, out-of-paper comparisons and honest sensitivity tests."""
from kit import *
def evals():
    dec=[];cvtab=[];raw=[];deleted=[];outer=[];info=[];parts=[]
    for i,q in D.items():
        info.append([i,q.n,q.x,q.y,miss.get(i,(0,))[0],G[i]])
    for m,z in variants().items():
        for weighted in [False,True]:
            x,y,b,h,t=decomp(z,weighted)
            for tag,o in [('between',b),('within',h),('pooled',t)]:
                dec.append([m,'rows'if weighted else 'papers',tag,len(z),sum(q.n for q in z.values()),x,y,*o,cor(o),o[1]/o[0]if o[0]else None,cor(o)**2 if cor(o)!=None else None,spearman(z)if tag=='between'and not weighted else None])
        splits={'paper':None}
        if m=='main':splits.update(dict(author=G,shared2=clusters(2)))
        for tag,group in splits.items():
            fit=cv(z,group)
            for rule,est in fit.items():
                base=fit['base']
                cvtab.append([m,tag,rule,*score(z,est,base)])
                if m in ['main','three','two']:
                    for i,q in z.items():
                        train=len(z)-1 if not group else sum(group[i]!=group[j]for j in z)
                        raw.append([m,tag,rule,i,train,q.y,base[i],est[i],abs(q.y-est[i]),(q.y-est[i])**2-(q.y-base[i])**2])
                if m=='main'and rule in ['base','between','byN','row','row_base']:
                    for cl,sub in [('all',z),('small',{i:q for i,q in z.items()if q.n<3}),('large',{i:q for i,q in z.items()if q.n>=3})]:
                        for count in [True,False]:
                            w=[q.n if count else 1 for q in sub.values()]
                            mse=wavg([(q.y-est[i])**2 for i,q in sub.items()],w)
                            m0=wavg([(q.y-base[i])**2 for i,q in sub.items()],w)
                            parts.append([tag,rule,cl,'rows'if count else 'papers',len(sub),mse,sqrt(mse),mse-m0])
        if m in ['main','three','complete','two','both']:
            for i in z:
                v=without(z,i);r=cv(v)
                deleted.append([m,i,cor(decomp(v)[2]),spearman(v),*score(v,r['between'],r['base'])])
        if m in ['main','three']:
            for i,q in Ext.items():
                model=predict(z,q.x)
                for name,t in model.items():
                    outer.append([m,i,q.n,name,q.x,q.y,t,abs(q.y-t),abs(q.y-t)-abs(q.y-model['base'])])
    hd=' n MSE RMSE MAE deltaMSE reduction deltaMAE better equal maxAE'
    write('means','id n avg_tm avg_recovery missing cluster',info)
    write('decomposition','mode weight level papers n mean_x mean_y var_x cov var_y r slope Rsq rank_r',dec)
    write('results','mode split rule'+hd,cvtab)
    write('validation','mode split rule id train true baseline fitted absolute_error delta_squared',raw)
    write('delete','mode deleted r rank_r'+hd,deleted)
    write('external','train test n rule x y fitted absolute_error delta_absolute',outer)
    write('strata','split rule group testweight papers MSE RMSE deltaMSE',parts)
    for m in ['main','three','complete']:
        print(m,[(v[2],round(v[5],3),round(float(v[7]),3))for v in cvtab if v[:2]==[m,'paper']])
        a=[v[8]for v in deleted if v[0]==m]
        print('deletion',min(map(float,a)),max(map(float,a)),sum(v<0 for v in a))
    for v in parts:
        if v[:2]==['paper','between']:print(*[f(k) if isinstance(k,(F,float))else k for k in v])
    for v in outer:
        if v[3]in ['base','between']:print(v[0],v[1],v[3],f(v[6]),f(v[7]))
if __name__=='__main__':evals()
