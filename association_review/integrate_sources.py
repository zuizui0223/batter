"""Normalize existing author-table transcriptions into separate source modules.
No added binary capture rows or assumed independence. Source-native labels retained.
"""
import sys,json,io,hashlib
from pathlib import Path
import pandas as pd
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parent/'v27'))
from common import raw
sal=json.loads((p/'source_0.json').read_text())
fruit=json.loads((p/'source_1.json').read_text())
rows=[]
early=sal['early']
for bat,values in early['rows'].items():
    assert sum(values[:-1])==values[-1]
    for i,(food,n) in enumerate(zip(early['columns'][:-1],values[:-1])):
        rows.append(dict(source_id='munster2008_table2',campaign_id='SaltoMorato_2007_2008_diet',forest='SaltoMorato',period='2007-12/2008-10',bat_original=bat,food_original=food,food_resolution='family_or_category',count=n,denominator=values[-1],denominator_definition='sum of source food-category counts; not number of independent bats',zero_status='source_table_zero' if n==0 else 'nonzero',locator=f'Table 2:{bat}:{food}',source_url=early['url'],source_blob='',admission='diet_only'))
late=sal['late']
tab=pd.read_csv(io.StringIO(late['raw']),sep='\t',index_col=0)
for bat in tab.columns:
    for food,n in tab[bat].items():
        rows.append(dict(source_id='porto_supi_2013_2014_matrix',campaign_id='SaltoMorato_2013_2014_diet',forest='SaltoMorato',period='2013/2014',bat_original=bat,food_original=food,food_resolution='native plant label; unresolved names retained',count=n,denominator=tab[bat].sum(),denominator_definition='sum of source incidence counts; not independent individuals or consumed biomass',zero_status='source_matrix_zero' if n==0 else 'nonzero',locator=f'author matrix:{bat}:{food}',source_url='https://doi.org/10.1002/oik.11609',source_blob=late['blob'],admission='diet_only; possible overlap with layer-resolved diet view'))
diet=pd.DataFrame(rows);diet.to_csv(p/'diet_native_additions.csv',index=False)
cap=sal['capture'];wide=pd.read_csv(io.StringIO(cap['raw']))
cp=wide.melt(id_vars=['species','effort_m2h_per_layer'],var_name='layer_original',value_name='count')
cp['source_id']='carvalho2015_table1';cp['campaign_id']='capture_SaltoMorato';cp['forest']='SaltoMorato';cp['period']='2013/2014';cp['source_url']='https://hdl.handle.net/1884/41807';cp['source_blob']=cap['blob'];cp['locator']='chapter 1 table 1';cp['record_unit']='source capture counts';cp['admission']='alternative native 3-layer representation; do not append to pooled binary'
cp.to_csv(p/'capture_native_additions.csv',index=False)
existing=raw[raw.landscape_id.eq('SaltoMorato')][['taxon_key','lower_count','upper_count','count_total','source_url']].copy()
cmp=wide.merge(existing,left_on='species',right_on='taxon_key',how='outer',indicator=True)
cmp['exact_low_vs_mid_high']=(cmp.low==cmp.lower_count)&(cmp.middle+cmp.high==cmp.upper_count)
cmp['exact_low_mid_vs_high']=(cmp.low+cmp.middle==cmp.lower_count)&(cmp.high==cmp.upper_count)
cmp['exact_low_vs_high']=(cmp.low==cmp.lower_count)&(cmp.high==cmp.upper_count)
cmp['native_total']=cmp.low+cmp.middle+cmp.high
cmp.to_csv(p/'salto_duplicate_audit.csv',index=False)
ex=pd.DataFrame(fruit['rows'],columns=['bat_original','guild_original','control','treatment']).melt(id_vars=['bat_original','guild_original'],var_name='arm',value_name='count')
ex['source_id']='el_ocote_fruit_addition_table1';ex['campaign_id']='ElOcote_fruit_addition';ex['forest']='ElOcote';ex['bait_height_m']=ex.arm.map({'treatment':fruit['fruit_height_m']});ex['bait_kg']=ex.arm.map({'treatment':fruit['fruit_kg']});ex['arm_total']=ex.arm.map({'control':fruit['total_control'],'treatment':fruit['total_treatment']});ex['source_url']='https://doi.org/'+fruit['doi'];ex['effort']=None;ex['record_unit']='pooled capture counts across source arm';ex['admission']='experiment only; no upper/lower contrast and no per-site or effort denominator'
assert ex.groupby('arm')['count'].sum().to_dict()=={'control':375,'treatment':355}
ex.to_csv(p/'experiment_native_additions.csv',index=False)
print('diet cells',len(diet),'positive',sum(diet['count']>0),'capture cells',len(cp),'experiment cells',len(ex))
print('capture matched species',sum(cmp._merge=='both'),'exact low vs middle+high',sum(cmp.exact_low_vs_mid_high),'low+middle vs high',sum(cmp.exact_low_mid_vs_high),'low vs high',sum(cmp.exact_low_vs_high))
