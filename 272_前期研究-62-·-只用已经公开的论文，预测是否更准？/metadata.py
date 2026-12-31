"""Optional bibliographic audit. Only aggregate overlap counts and dates."""
import sys,csv,json,hashlib,unicodedata
from pathlib import Path
def read(p,h):
    t=Path(p).read_bytes()
    assert hashlib.sha256(t).hexdigest()==h
    return json.loads(t)
def clean(t):
    return ''.join(s for s in unicodedata.normalize('NFKD',t).lower()if s.isalpha())
def check(db,pub,author):
    data=read(db,'034ca70c553680690310b03fafc891dea3ed547483f200460a443d264bafdae8')
    e=read(pub,'e39427bc7b317f90cc7a537244d64da92dae23da3deb291d7ad90f2355e96593')
    a=read(author,'9e2d8573ae352799f79efd13f63f5dab0c4022990209c0dff7bd563bdb4383ed')
    ep={r['doi'].lower():r for r in e['resultList']['result']}
    oa={r['doi'].lower().removeprefix('https://doi.org/'):r for r in a['results']}
    cnt={}
    for r in data:
        if r['Origin']['Source']['value'] not in ('Alpaca','Camel','Llama')or r['Tm']['Circular dichroism']['value']is None:continue
        k=r['Info']['Reference']['DOI'].split('doi.org/')[-1].split('/doi/')[-1].lower()
        cnt.setdefault(k,[0,0])[int(r['Tm']['Refolding (%)']['value']is None)]+=1
    keys=sorted(cnt,key=lambda k:(-cnt[k][0],-cnt[k][1],k))
    mapping={f'P{i:02}':k for i,k in enumerate(keys,1)}
    mapping['W']='10.3389/fbioe.2024.1440150'
    def author_sets(k):
        return {x['author']['id']for x in oa[k]['authorships']}-{None},{clean(x['lastName'])+clean(x['firstName'])[:1]for x in ep[k]['authorList']['author']if x.get('lastName') and x.get('firstName')}
    source=Path(__file__).parent/'source'
    with open(source/'articles.csv',encoding='utf8')as fp:
        for r in csv.DictReader(fp):
            if r['id']in ('P','L'):continue
            t=ep[mapping[r['id']]]
            assert r['first']==t['firstPublicationDate']and r['indexed']==t['firstIndexDate']and r['issue_year']==t['pubYear']
            if r['id']not in ('W','P27'):assert r['first']==t['electronicPublicationDate']
    with open(source/'cross.csv',encoding='utf8')as fp:
        for r in csv.DictReader(fp):
            u,v=author_sets(mapping[r['a']]);m,n=author_sets(mapping[r['b']])
            assert [len(u&m),len(v&n)]==[int(r['shared_ids']),int(r['shared_names'])]
    print('Checked 17 publication dates and 120 author overlaps. P and L refer to the linked journals.')
if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=4:raise SystemExit('python metadata.py database.json epm.json oa.json')
    check(*sys.argv[1:])
