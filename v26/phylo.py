"""Age support on the raw v25 expanded LD3/LD5 rule. python phylo.py"""
from pathlib import Path
from itertools import combinations
import numpy as np,pandas as pd,base64,io,zipfile,hashlib
out=Path(__file__).resolve().parent
root=out.parent
out.mkdir(exist_ok=True,parents=True)
q=root/'prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer'
p=root/'prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
a=pd.read_csv(zipfile.ZipFile(io.BytesIO(base64.b64decode(p.read_bytes()))).open('pair_decisions_v09.csv'))
c=pd.read_csv(q/'wing_convergence/castillo2020_table1_means.csv').query("flag=='ok'").set_index('species')
assert c.index.is_unique
b=a.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>=5 and digit_unflagged==1")
b=b[(~b.landscape_id.isin(['Pinkaiti','Catuaba','Tolima','PedrasGrandes']))&(b.taxon_key.isin(c.index))].copy()
b['R']=b.taxon_key.map(c.LD3/c.LD5)
assert not b.duplicated(['panel_id','taxon_key']).any()
path=q/'node_ages.npz'
assert hashlib.sha256(path.read_bytes()).hexdigest()=='0081a5948191e33b3f9914f4dbe2934d1affa76861962bf3a4d459abc88830e1'
with np.load(path,allow_pickle=False) as z:
    age=z['ages_ma']; tips=z['names'].tolist();draws=z['draw_indices']
assert age.shape==(20,126,126) and np.allclose(age,age.transpose(0,2,1)) and np.isfinite(age).all() and len(set(tips))==126
ix={n:i for i,n in enumerate(tips)}
entries=[]
for panel,g in b.groupby('panel_id'):
    assert g.effort_ratio.nunique()==1
    for i,j in combinations(g.sort_values('taxon_key').itertuples(),2):
        rank=np.sign(i.upper_count*j.count_total-j.upper_count*i.count_total)
        if not rank:continue
        x,y=i.taxon_key,j.taxon_key
        entries.append([i.landscape_id,panel,x,y,(1+rank*np.sign(i.R-j.R))/2,abs(np.log(i.R/j.R)),min(i.count_total,j.count_total),min(c.loc[x,'n'],c.loc[y,'n']),x.split('_')[0]==y.split('_')[0],ix.get(x,-1),ix.get(y,-1)])
data=pd.DataFrame(entries,columns='forest panel a b hit abs_loggap min_n vouchers congeneric i j'.split())
base=data[(data.i>=0)&(data.j>=0)].copy()
trees=age[:,base.i,base.j];base['median']=np.median(trees,axis=0)
def score(d):
    F=d.groupby(['forest','panel']).hit.mean().groupby(level=0).mean()
    D=d.groupby(['a','b','forest']).hit.mean().groupby(level=[0,1]).mean()
    gap=d.drop_duplicates(['a','b']).abs_loggap.median()
    return [len(set(d.a)|set(d.b)),len(F),len(D),len(d),F.mean(),D.mean(),d.hit.mean(),sum(F>.5),gap]
def tab(d,x):
    return [(label, *score(d[mask])) for label,mask in [
        ('all_matched',x>0),('same_genus',d.congeneric),('different_genus',~d.congeneric),('le10',x<=10),('10_20',(x>10)&(x<=20)),('20_30',(x>20)&(x<=30)),('gt30',x>30),('le20',x<=20),('le20_different_genus',(x<=20)&~d.congeneric)]]
cols='group taxa forests dyads comparisons equal_forest equal_dyad pooled forests_above_half median_abs_loggap'.split()
allres=score(data)
assert allres[:4]==[40,14,455,769] and np.allclose(allres[4:6],[.6876648281237215,.7871428571428571])

if __name__ == "__main__":
    r=[]
    for key,d in [('primary',base),('n10',base[base.min_n>=10]),('voucher2',base[base.vouchers>=2])]:
        for row in tab(d,d['median']):r.append((key,*row))
    r=pd.DataFrame(r,columns=['scenario']+cols)
    r.to_csv(out/'age_summary.csv',index=False)
    u=sorted(set(data.a)|set(data.b))
    pd.DataFrame([[s,s in ix,int(s in ix and c.loc[s,'n']>=2)] for s in u],columns=['taxon','tree_match','tree_and_2_vouchers']).to_csv(out/'age_coverage.csv',index=False)
    print('Unmatched taxa',set(u)-set(ix))
    assert np.min(trees)>0
    print(r.iloc[:9].round(4).to_string(index=False))
    d=pd.DataFrame([(draw,*row) for draw,tree in zip(draws,trees) for row in tab(base,tree)],columns=['tree']+cols)
    d.to_csv(out/'age_draws.csv',index=False)
    print(d.groupby('group')[['equal_forest','equal_dyad','dyads']].agg(['min','max']).round(4))
