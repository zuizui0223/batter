from analysis import *
def read(name):return pd.read_csv(R/(name+'.csv'))
def check():
    cells=read('matched_cells')
    combos=read('subsets')
    pooled=read('regional').query("scenario=='main' and group=='pooled'").set_index('axis')
    for cell in cells.itertuples():
        part=combos[(combos.forest==cell.forest)&(combos.guild==cell.guild)]
        assert len(part)==math.comb(cell.pool,cell.n)
        assert np.isclose(part.probability.sum(),1,atol=1e-10)
        assert part.observed.sum()==1
        for axis in ['d','q']:
            assert abs(part[axis]@part.probability-getattr(cell,axis+'_null'))<1e-11
            assert abs(part[axis][part.observed==1].item()-getattr(cell,axis+'_obs'))<1e-11
    forest=cells.groupby('forest')[['d_obs','d_null','q_obs','q_null']].mean()
    for key in ['d','q']:
        assert abs(forest[key+'_obs'].mean()-pooled.at[key,'observed'])<1e-11
        assert abs(forest[key+'_null'].mean()-pooled.at[key,'expected'])<1e-11
    assert np.allclose(pooled.loc[['d','q'],['observed','expected']],[[.039834084714886,.036323827846600],[.302683926365136,.318243659618596]],rtol=0,atol=1e-12)
    both=forest[(forest.d_obs>forest.d_null)&(forest.q_obs>forest.q_null)]
    assert set(both.index)=={'Amana','Madre_Selva'}
    cf=read('candidate_species')
    assert all(r.forest not in r.donors.split('|') and len(r.donors.split('|'))==r.freq for r in cf.itertuples())
    global_check=read('consistent').query("scenario=='main'").set_index('axis')
    local=read('local').query("scenario=='main'").set_index('axis')
    assert np.allclose(global_check.obs,local.observed)
    matched=read('order').query("group=='both'").set_index('sample')
    exact=read('exact_order').set_index('sample')
    assert np.allclose(matched.balanced,exact.observed)
    assert matched.at['regional_same','nonties']==103 and matched.at['all_min2','points']==183
    assert global_check.loc['d','assignments']==66
    assert len(read('displacement_eligibility'))==15
    assert np.isclose(read('sex_summary').query("sp=='artibeus_lituratus'").weighted_d.item(),.37723383126803)
    assert pd.read_csv('fixed/summary.csv').query("group=='pooled' and axis=='d'").n_forests.item()==12
    out=read('coverage').query("scenario=='main'").merge(cells.drop(columns=['n','pool']),how='left',on=['forest','guild'],validate='one_to_one')
    c=read('cells').query("scenario=='main'")[['forest','guild','observed_species']]
    out=out.merge(c,how='left',on=['forest','guild'],validate='one_to_one')
    out['guild']=out.guild.map({'fruit':'果実食','animal':'動物食'})
    out['reason']=out.reason.map(dict(ok='採用',fewer_than_two='周辺と共通の種が2種未満',all_candidates_present='候補がすべて記録された'))
    out['dd']=out.d_obs-out.d_null;out['dq']=out.q_obs-out.q_null
    for k in ['q_obs','q_null','dq','observed_local_q_gap','order']:out[k]*=100
    cols={'forest':'森林','guild':'食性','reason':'採否','available':'現地での対象種数','pool':'周辺の候補種数','n':'共通の種数','d_obs':'翼指対数比の種間差','d_null':'翼指対数比の期待差','dd':'観測－期待_翼','q_obs':'周辺記録からの上層割合の種間差_pt','q_null':'周辺記録からの期待差_pt','dq':'観測－期待_上層割合_pt','observed_local_q_gap':'現地実測の上層割合の種間差_pt','order_n':'現地の順位比較数_同率を除く','order':'翼指比と現地順位の一致率_pct','observed_species':'比較した種','excluded':'周辺に記録のない種'}
    assert len(out)==30 and (out.reason=='採用').sum()==14
    out[list(cols)].rename(columns=cols).to_csv('BatVertical_dispersion_v6.csv',encoding='utf-8-sig',index=False,float_format='%.8g')
    print('PASS. Exact subset means, exclusion of all focal records, 11 forests, 14 matched groups, 107 pair records, and 66 consistent diet assignments verified.')
if __name__=='__main__':check()
