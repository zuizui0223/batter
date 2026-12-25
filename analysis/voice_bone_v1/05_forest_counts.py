"""31 Tier A forests against the forests used, and the two left-out forests put back."""
from common import *
M=D[(D.method=='capture')|(D.landscape_id!='Greensboro')]; c=M[M.method=='capture']; a=M[M.method=='acoustic']
print('forests: nets',c.landscape_id.nunique(),'recordings',a.landscape_id.nunique(),'union',M.landscape_id.nunique(),'species',M.taxon_key.nunique(),'captures',int(c.n.sum()),'recordings',int(a.n.sum()))
T=pd.read_csv(IN/'tolima.csv'); T=T.assign(panel_id='Tolima',landscape_id='Tolima',method='capture',r=1.,n=T.lower+T.upper,u=T.upper,q=T.upper/(T.lower+T.upper))   # upper effort unknown: ORDER ONLY
for k in SP.columns: T[k]=T.taxon_key.map(SP[k])
T['tree']=T.taxon_key; T['genus']=T.taxon_key.str.split('_').str[0]; P=pd.concat([ph,T[T.fam=='Phyllostomidae']],ignore_index=True)
R=[test(ph,'lr','bone, main'),test(P,'lr','bone, with Tolima (order only)'),test(ie,'lb','voice, main'),test(ac[ac.inv>=90],'lb','voice, with Greensboro')]
R=pd.DataFrame(R); R.loc[1,['similar','different','forests_both','wider','gap_p_shuffle','gap_p_tree','slope','slope_p_shuffle','slope_p_tree']]=np.nan; R.to_csv(OUT/'forest_counts_sensitivity.csv',index=False); print(R[['set','forests','species','dyads','order_pct','order_p_shuffle','order_p_tree','gap_p_shuffle','gap_p_tree']].round(4).to_string())
print('rank model, bone with Tolima',fmt(out(rankfit(P,['lr']),'lr'))); print('rank model, voice with Greensboro',fmt(out(rankfit(ac[ac.inv>=90],['lb']),'lb')))
