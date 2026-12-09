"""Jung & Threlfall (2018) Table S2 exact-label validation, fixed V55B 160-name roster.
The 108-species original analysis is not available; this is a distinct matched cohort.
Run: python external_guild_validation.py --input-dir /mnt/data --out /mnt/data/external_guild_result.json
"""
import argparse, collections as C, hashlib, io, json, re, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from docx import Document
from scipy.linalg import cholesky, solve_triangular
from scipy.stats import t

PIN={
    'rspb20181222_si_002.docx':'55fed8f42f9c7a5bb0985973b14eddbf2ce98482abf914abc239975d023adbae',
    'v55b-regional-exposure.zip':'f89ed6e8ffad938109cf938d6babb3a76213f83d6fa89450b66a5c748a32bd3b',
    'v34-acoustic-guild-validation.zip':'81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4',
    'physical-wing-guild-validation.zip':'fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09',
}
MEMBERS={'candidate_table.csv':'69e15fab346a9c0b49aa7d9829763415a14cb5d1988b80b3223d4d9a3ae4fb74','primary_LSA_physical.csv':'99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b','macro_fd_v55b_phylo.npz':'d969cb8a3230db2abe8cf9ba700bbd89f5da3000870c35472e5787848d05be69'}
CODES=['OA','EA','ET','NG','NF']
ENDPOINTS=['AR','WL_N_m2','PF','duration']

def sha(b):return hashlib.sha256(b).hexdigest()
def norm(s):return re.sub(r'\s+','_',str(s).strip().lower())
def read(p):
    b=p.read_bytes();assert sha(b)==PIN[p.name];return b
def member(folder,file,name):
    with zipfile.ZipFile(io.BytesIO(read(folder/file))) as z:
        assert z.testzip() is None
        b=z.read(name);assert sha(b)==MEMBERS[name];return b

def fit(d,K,trait,lam):
    X=np.column_stack([np.ones(len(d)),d.guild.eq('OA').astype(float),np.log(d.BM)])
    y=np.log(d[trait].to_numpy(float));M=lam*K+(1-lam)*np.eye(len(d))
    L=cholesky(M,lower=True);x=solve_triangular(L,X,lower=True);z=solve_triangular(L,y,lower=True)
    assert np.linalg.matrix_rank(x)==3
    beta=np.linalg.lstsq(x,z,rcond=None)[0];df=len(y)-3
    sigma2=np.sum((z-x@beta)**2)/df
    se=np.sqrt(sigma2*np.linalg.inv(x.T@x)[1,1]);q=t.ppf(.975,df)
    # independent GLS formula check using original inverse system
    qx=np.linalg.solve(M,X);qy=np.linalg.solve(M,y)
    direct=np.linalg.solve(X.T@qx,X.T@qy)
    assert np.allclose(beta,direct,atol=1e-9,rtol=1e-9)
    return {'n':len(d),'OA':int(d.guild.eq('OA').sum()),'narrow':int(d.guild.ne('OA').sum()),'lambda':lam,'log_ratio':float(beta[1]),'se':float(se),'df':df,'percent':float(100*np.expm1(beta[1])),'lower95':float(100*np.expm1(beta[1]-q*se)),'upper95':float(100*np.expm1(beta[1]+q*se)),'p':float(2*t.sf(abs(beta[1]/se),df))}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input-dir',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);args=ap.parse_args();folder=args.input_dir
    d=Document(io.BytesIO(read(folder/'rspb20181222_si_002.docx')));assert len(d.tables)==1
    table=d.tables[0];assert len(table.rows)==185 and [c.text.strip() for c in table.rows[0].cells][:5]==['Genus','species','Dataset','Guild','R']
    rows=[];ex=[];raw=C.Counter();family=None;n=0
    for k,r in enumerate(table.rows[1:],2):
        c=[x.text.strip() for x in r.cells]
        if not any(c):continue
        if c[0]==c[1] and c[0].endswith('IDAE'):family=c[0];continue
        assert family is not None;n+=1;raw[c[3]]+=1
        if not re.fullmatch('[A-Za-z-]+',c[0]) or not re.fullmatch('[A-Za-z-]+',c[1]) or c[3] not in CODES:
            ex.append({'row':k,'genus_raw':c[0],'species_raw':c[1],'guild_raw':c[3]});continue
        rows.append({'species':norm(c[0]+' '+c[1]),'source_family':family.lower(),'guild':c[3],'source_row':k})
    lab=pd.DataFrame(rows);assert n==174 and len(lab)==166 and not lab.species.duplicated().any()
    phy=np.load(io.BytesIO(member(folder,'v55b-regional-exposure.zip','macro_fd_v55b_phylo.npz')),allow_pickle=False)
    names=list(phy['names']);K=phy['cov'];assert len(set(names))==len(names)==160 and K.shape==(160,160)
    assert np.allclose(K,K.T,atol=1e-12) and np.allclose(np.diag(K),1,atol=1e-12) and np.linalg.eigvalsh(K).min()>0
    ix={s:i for i,s in enumerate(names)}
    a=pd.read_csv(io.BytesIO(member(folder,'v34-acoustic-guild-validation.zip','candidate_table.csv')));a['species']=a.Species.map(norm);a=a.rename(columns={'Call  Dur':'duration','Family':'family'});a.family=a.family.str.strip().str.lower();assert not a.species.duplicated().any()
    w=pd.read_csv(io.BytesIO(member(folder,'physical-wing-guild-validation.zip','primary_LSA_physical.csv')));w['species']=w['scientificName.iucn'].map(norm);assert not w.species.duplicated().any()
    d=lab[lab.species.isin(names)].merge(a[['species','family','BM','PF','duration']],on='species',validate='one_to_one').merge(w[['species','AR','WL_N_m2']],on='species',validate='one_to_one').sort_values('species').reset_index(drop=True)
    assert len(d)==73 and set(d.species)==set(lab.species)&set(names)
    assert np.isfinite(d[['BM']+ENDPOINTS].to_numpy()).all() and (d[['BM']+ENDPOINTS]>0).all().all()
    d['genus']=d.species.str.split('_').str[0]
    counts={c:{'n':len(q),'genera':q.genus.nunique(),'families':q.family.nunique(),'family_counts':q.family.value_counts().to_dict()} for c,q in d.groupby('guild')}
    assert {c:v['n'] for c,v in counts.items()}=={'OA':14,'EA':27,'ET':4,'NG':12,'NF':16}
    # Predeclared support gate. Never fit an unsupported NF-versus-NG contrast.
    narrow=d[d.guild.isin(['NG','NF'])];oa=d[d.guild.eq('OA')]
    assert min(len(oa),len(narrow))>=10 and min(oa.genus.nunique(),narrow.genus.nunique())>=3
    assert counts['NF']['genera']==2
    h=d[d.guild.isin(['OA','NG','NF'])].copy();hidx=[ix[s] for s in h.species];HK=K[np.ix_(hidx,hidx)]
    estimates={trait:[fit(h,HK,trait,lam) for lam in [0,.5,1]] for trait in ENDPOINTS}
    primary={trait:estimates[trait][-1].copy() for trait in ['AR','WL_N_m2']}
    p=sorted((v['p'],k) for k,v in primary.items());prev=0
    for i,(v,k) in enumerate(p):
        prev=max(prev,min(1.,(len(p)-i)*v));primary[k]['holm_p']=prev
    gate=all(v['percent']>0 and v['holm_p']<.05 for v in primary.values())
    loo={}
    for f in sorted(h.family.unique()):
        z=h[h.family.ne(f)];k=[ix[s] for s in z.species]
        if z.guild.eq('OA').any() and z.guild.ne('OA').any() and len(z)>3:
            loo[f]={trait:fit(z,K[np.ix_(k,k)],trait,1) for trait in ['AR','WL_N_m2']}
    out={'status':'OPEN_NARROW_SCORED_NF_NG_SUPPORT_STOP','design':'a41c63aba6c8b622752389a32aade28d0259fcfd','scope':'external guild labels on previously used traits; not original 108-species replay, not independent field sample','source_rows':n,'raw_codes':dict(raw),'strict_source_names':len(lab),'excluded_source_rows':ex,'matched_species':len(d),'matched_counts':counts,'family_disagreements':d.loc[d.family.ne(d.source_family),['species','source_family','family']].to_dict('records'),'open_narrow':{'primary':primary,'primary_pass':gate,'all_lambdas':estimates,'family_deletion':loo},'narrow_guild':{'status':'SUPPORT_STOP','reason':'NF has only 2 genera; 3 required','NF':counts['NF'],'NG':counts['NG'],'no_equivalence_test':True},'labels':d[['species','guild','family','source_family','source_row']].to_dict('records'),'inputs':PIN,'member_hashes':MEMBERS}
    args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'status':out['status'],'counts':counts,'primary':primary,'primary_pass':gate,'sensitivity':{k:[(x['lambda'],x['percent'],x['lower95'],x['upper95']) for x in v] for k,v in estimates.items()},'leave_family_range':{k:[min(v[k]['percent'] for v in loo.values()),max(v[k]['percent'] for v in loo.values())] for k in primary},'family_disagreements':out['family_disagreements']},indent=2))
if __name__=='__main__':main()
