"""Regional native data intake and strictly separate historical conditional test."""
from pathlib import Path
import argparse, sqlite3, shutil, json, math
import pandas as pd
p=argparse.ArgumentParser();p.add_argument('base');p.add_argument('output');a=p.parse_args()
assert not Path(a.output).exists()
shutil.copyfile(a.base,a.output)
c=sqlite3.connect(a.output);root=Path(__file__).parent
def metrics(view): return c.execute(f'select count(*),count(distinct pair_id),count(distinct landscape_id) from {view}').fetchone()
assert metrics('v6_retrospective_binary')==(1554,777,31)
def put(file,table,source,locator):
    d=pd.read_csv(root/file)
    d['source_url']=source;d['source_locator']=locator
    d.to_sql(table,c,index=False,if_exists='fail');return d
s='https://gn.chm-cbd.net/sites/gn/files/2021-12/35%20RAP%20Bulletin_PIC%20DE%20FON.pdf'
g=put('simandou2004.csv','v7_simandou_method_incidence',s,'Table 6.3 p73')
assert g.total.sum()==275 and g.shape[0]==21
assert list(g.iloc[:,2:7].sum())==[12,7,12,17,10]
e=put('simandou_effort.csv','v7_simandou_effort',s,'Tables 6.1-6.2 p70-71; results p71')
assert e.iloc[:3].captures.sum()==276
h='https://doi.org/10.1017/S0266467404001737'
t=put('hodgkison2004_traits.csv','v7_hodgkison_traits',h,'Table 1 and Figure 4 p671')
assert len(t)==8 and t.fig4_capture_n.sum()==325
v=put('hodgkison2004_layers.csv','v7_hodgkison_layers',h,'Methods p669; results p670')
assert sum(v.effort_m2h)==72306
put('zubaid1994_margins.csv','v7_zubaid_meta_margins','https://github.com/schefferslab/Vert-Strata-Meta/blob/master/data/stripped_data/curation/plots.csv','curation plots Zubaid_1994; secondary source; not original')
pd.read_csv(root/'source_audit.csv').to_sql('v7_source_audit',c,index=False,if_exists='fail')
# A distinct design tier: observation comparison for previously archived,
# nonmatched-season historical samples. No new count claims from existing aux rows.
c.execute('''CREATE TABLE v7_francis_historical AS SELECT landscape AS landscape_id,taxon_original,lower(replace(taxon_original,' ','_')) AS taxon_key,layer,CAST(count AS INTEGER) AS count,CAST(effort_net_nights AS REAL) AS effort_net_nights,sampling_period,height_note,admission AS original_admission,source_doi,original_table,'historical_conditional_only' AS validation_tier FROM aux_francis WHERE landscape IN ('Kuala_Lompat','Sepilok')''')
d=pd.read_sql('select * from v7_francis_historical',c)
assert len(d)==44
base=pd.read_sql("""select landscape_id,pair_id,taxon_key,layer,count,effort_upper_lower_ratio from v6_retrospective_binary where landscape_id in ('Makiling','Palanan','Polillo_Sibulan') AND method='capture'""",c)
# Fix donor model and metrics without optimizing against the historical target.
# Laplace 0.5 pseudocount per observed donor pair; equal donor-landscape weights;
# binomial conditional on observed target species totals, not a composition forecast.
pred={}; q_by={}
for (land,key),group in base.groupby(['landscape_id','taxon_key']):
    qs=[]
    for _,pair in group.groupby('pair_id'):
        if len(pair)!=2: continue
        rr=pair.effort_upper_lower_ratio.iloc[0]
        if pd.isna(rr) or rr<=0: continue
        l=pair.loc[pair.layer=='lower','count'].iloc[0];u=pair.loc[pair.layer=='upper','count'].iloc[0]
        q=((u+.5)/rr)/(l+.5+(u+.5)/rr)
        qs.append(q)
    if qs:q_by.setdefault(key,[]).append(sum(qs)/len(qs))
pred={k:sum(x)/len(x) for k,x in q_by.items()}
scores=[];detail=[]
for site,target in d.groupby('landscape_id'):
    pairs=target.pivot(index='taxon_key',columns='layer',values='count')
    pairs=pairs[pairs.sum(axis=1)>0]
    selected=pairs.loc[pairs.index.intersection(pred)]
    assert len(selected)>0
    r=target.loc[target.layer=='subcanopy','effort_net_nights'].iloc[0]/target.loc[target.layer=='ground','effort_net_nights'].iloc[0]
    common=sum(pred[k] for k in selected.index)/len(selected)
    for multiplier in (.5,1,2):
        losses={}
        for model in ('neutral','pooled_history','species_history'):
            ll=0; cnt=0
            for key,x in selected.iterrows():
                q=.5 if model=='neutral' else common if model=='pooled_history' else pred[key]
                rr=r*multiplier; p_obs=rr*q/(1-q+rr*q)
                l,u=int(x.ground),int(x.subcanopy);cnt+=l+u
                ll-=l*math.log(1-p_obs)+u*math.log(p_obs)
                detail.append(dict(landscape_id=site,taxon_key=key,model=model,effort_multiplier=multiplier,expected_upper=p_obs,ground=l,upper=u))
            losses[model]=ll/cnt
        scores.append(dict(landscape_id=site,effort_multiplier=multiplier,observed_taxa=len(pairs),matched_taxa=len(selected),total_capture_records=int(pairs.sum().sum()),scored_capture_records=int(selected.sum().sum()),**losses))
pd.DataFrame(scores).to_sql('v7_francis_conditional_scores',c,index=False,if_exists='fail')
pd.DataFrame(detail).to_sql('v7_francis_conditional_detail',c,index=False,if_exists='fail')
assert metrics('v6_retrospective_binary')==(1554,777,31)
c.commit();assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
print(json.dumps(dict(retrospective_cells_pairs_landscapes=metrics('v6_retrospective_binary'),new_strict_holdouts=0,historical_conditional_test_forests=2,historical_source_rows=len(d),historical_scores=scores,simandou_species=len(g),simandou_tabulated_total=int(g.total.sum()),simandou_reported_total=276,hodgkison_trait_species=len(t),hodgkison_effort_m2h=int(v.effort_m2h.sum()),hodgkison_fig4_reported_n=int(t.fig4_capture_n.sum()),hodgkison_total_captures=352,integrity='ok'),indent=2))
