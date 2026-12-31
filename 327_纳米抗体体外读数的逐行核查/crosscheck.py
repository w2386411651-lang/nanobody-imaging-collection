"""Independent route: PDF word coordinates, pandas joins, matrix rescore."""
from pathlib import Path
import logging, json, re
import numpy as np
import pandas as pd
import pdfplumber

def close(a,b):
    np.testing.assert_allclose(a,b,atol=1e-10,rtol=1e-10)

def pdf_rows(path):
    logging.disable(logging.WARNING)
    with pdfplumber.open(path) as doc:
        def block(page,top,xpositions):
            words=doc.pages[page-1].extract_words()
            return [[next(w['text'] for w in words if abs(w['top']-(top+10*i))<2 and abs(w['x0']-x)<6) for x in xpositions] for i in range(6)]
        one=block(3,625,[91,499])
        five=block(11,131,[58,175,218])
    assert [t[0] for t in one]==[t[0] for t in five]
    return pd.DataFrame([(r[0].removeprefix('cAb-'),float(r[1]),float(r[2]),float(s[1])) for r,s in zip(five,one)],
                         columns=['key','T','Y','KD']).set_index('key')

def main():
    if not __debug__:raise RuntimeError('Run without -O')
    d=Path('inputs')
    ref=json.loads(Path('summary.json').read_bytes())
    paper=pdf_rows(d/'dumoulin.pdf')
    table=pd.read_csv('trace.csv')
    raw=json.loads((d/'NbThermo_database.json').read_bytes())
    subset=[t for t in raw if (t['Info']['Reference']['DOI'] or '').endswith('ps.34602')]
    assert len(subset)==6
    names=[t['Info']['Name']['value'].strip()[2:] for t in subset]
    anchors=[re.sub('[0-9]+$','',s) for s in names[1:4]]
    assert all(a.casefold() in t['Binding']['Antigen1']['name'].casefold() for a,t in zip(anchors,subset[1:4]))
    assert subset[4]['Structure']['PDB']['value']=='1OP9'
    joined=paper.loc[names]
    close(joined.values,table[['paper_tm','paper_cd_percent','paper_kd']].values)
    close(paper[['T','KD']].values,table[['db_tm','db_kd']].values)
    cd='Circular dichroism'
    cohort=pd.DataFrame([(t['id'],t['Info']['Reference']['DOI'],t['Tm'][cd]['value'],t['Tm']['Refolding (%)']['value'])
                     for t in raw if t['Origin']['Source']['value'] in ('Camel','Llama','Alpaca')],
                      columns=['i','g','t','y']).dropna(subset=['t']).set_index('i')
    vals=['%05d'%i for i in range(112,118)]
    close(cohort.loc[vals,'t'].values,table.db_tm)
    for label,z in ref['cohort'].items():
        s=cohort.copy()
        if label.endswith('519'):s=s.drop(index='00519')
        use={'base':[],'matched':[0,5],'three':[0,4,5],'paper':range(6),'name_only':range(6)}[label.replace('_without_519','')]
        for i in use:
            if not label.startswith('name_only'):s.loc[vals[i],'t']=joined['T'].iat[i]
            s.loc[vals[i],'y']=joined['Y'].iat[i]
        a=s.dropna(subset=['y']);m=s[s.y.isna()]
        assert len(a)==z['paired'] and len(m)==z['missing']
        x=a.t.to_numpy();y=a.y.to_numpy();b=m.t.to_numpy()
        close(np.corrcoef(x,y)[0,1],z['pearson'])
        close(a[['t','y']].rank().corr().iat[0,1],z['spearman'])
        close(-np.dot(x-x.mean(),y-y.mean())/(len(m)*np.std(b)*np.std(y)),z['required_missing'])
        X=np.r_[np.repeat(x,len(a)),np.repeat(sorted(b),len(a))]
        Y=np.repeat(y,len(a));mis=np.repeat(sorted(y),len(m))
        close([np.corrcoef(X,np.r_[Y,v])[0,1] for v in (mis[::-1],mis)],z['full_range'])
        for method in ['pearson','spearman']:
            sample=[]
            for group in set(a.g):
                frame=a.loc[a.g!=group,['t','y']]
                if method=='spearman':frame=frame.rank()
                sample.append(frame.corr().iat[0,1])
            close(np.quantile(sample,[0,.5,1]),z['loo'][method])
    pub=pd.read_csv(d/'public.csv',usecols=[0,3,4]).set_index('Id')
    original=pub.iloc[:,1].to_numpy()
    models=[]
    for f in sorted(d.glob('*_pred.csv')):
        pred=pd.read_csv(f)
        pred.index=pred['id'].str.rsplit('_',n=1).str[0]
        pred=pred.loc[pub.index]
        close(pred.tm,original)
        for key in pred.drop(columns=['id','tm']):
            matrix=pred[key].str.split('_',expand=True).to_numpy(float)
            models.append(('_expmeth_' in key,matrix))
    assert len(models)==64 and sum(k for k,_ in models)==56
    allp=np.stack([v for _,v in models])
    def losses(y,keep):
        ae=np.abs(allp[:,keep,:]-y[None,keep,None])
        return [ae.mean((1,2)),np.sqrt((ae**2).mean((1,2)))]
    baseline=losses(original,np.ones(640,bool))
    assert list(pub.index[[225,226,227]])==['NbThermo.00114','NbThermo.00115','NbThermo.00116/NbThermo.00130']
    for case,out in ref['scores'].items():
        y=original.copy()
        if case!='drop519_only':
            y[[225,226]]=joined['T'].values[[2,3]]
            if 'with_mean' in case:y[227]=original[227]+(joined['T'].iat[4]-table.db_tm.iat[4])/2
        keep=pub.index!='NbThermo.00519' if 'drop519' in case else np.ones(640,bool)
        assert sum(keep)==out['n']
        for m,old,new in zip(('mae','rmse'),baseline,losses(y,keep)):
            for k in ['common','all']:
                v=out[k][m];change=(new-old)[[h or k=='all' for h,_ in models]]
                close(np.quantile(change,[0,.5,1]),v['delta'])
                assert sum(change<0)==v['lower'] and sum(change>0)==v['higher']
    print('PASS | two coordinate tables, 10 cohort comparisons, 4 score scenarios, 64 columns x 3 repeats')
if __name__=='__main__':main()
