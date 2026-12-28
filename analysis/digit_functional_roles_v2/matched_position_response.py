"""Post-fit, strictly same-row position versus GEDI response diagnostics.
Not part of the frozen primary test family; different residual estimands.
"""
from pathlib import Path
src=Path(__file__).resolve().with_name('run.py')
exec(compile(src.read_text().split('# Main all-forest position and structural response:')[0],str(src),'exec'))
h=cohort(get_env(attach(a)),'capture_phyllo')
h=h.dropna(subset=FULL+['upper30','lower','center'])
# Both climate axes must use exactly the same repeated species/forest/panel rows.
q=prep(h,FULL,'center',ix,['upper30'])
q1=prep(q,FULL,'center',ix,['lower'])
q2=prep(q,FULL,'center',ix,[])
def keys(z):return set(map(tuple,z[['block','key']].to_numpy()))
assert keys(q)==keys(q1)==keys(q2) and len(q)==len(q1)==len(q2)==74 and q.forest.nunique()==13 and q.key.nunique()==15
MODELS.update({'one_size_FA':[c for c in FULL if c!='mass'],'one_size_mass':[c for c in FULL if c!='fa']})
out=[]
for spec in ['full','one_size_FA','one_size_mass']:
    cols=MODELS[spec]
    for ee in [[],['upper30'],['lower']]:
        a0=analyze(q,'capture_phyllo','binary','center',spec,ee,subset='postfit_exact_context_match')
        assert a0 is not None
        v,ds,so=a0;assert keys(v)==keys(q) and len(v)==74
        X,Y,H=ds;C=so[-1];terms=terms_for(cols,ee);full=loss(X,Y,C);null=loss(X[:,:0],Y,C)
        for nm,rr in {'d3':['d3'],'d5':['d5'],'digits':['d3','d5'],'audio':['peak','band'],'geometry':['ar','wl']}.items():
            jj=[i for i,c in enumerate(terms) if c.split('@')[0] not in rr];red=loss(X[:,jj],Y,C)
            assert red>=full-1e-10
            out.append(dict(model=spec,environment='+'.join(ee) or 'static',drop=nm,rows=len(v),species=v.key.nunique(),forests=v.forest.nunique(),contrast_dims=len(Y),full_R2=1-full/null,conditional_partial_R2=(red-full)/red))
pd.DataFrame(out).to_csv(O/'matched_position_response.csv',index=False)
pd.DataFrame(effects).drop(columns=['forest_names']).to_csv(O/'matched_position_effects.csv',index=False)
pd.DataFrame(diagnostics).drop(columns=['forest_names']).to_csv(O/'matched_position_diagnostics.csv',index=False)
print(pd.DataFrame(out).pivot_table(index=['model','environment'],columns='drop',values='conditional_partial_R2').round(4).to_string())
print('PASS: exact 74 rows, 13 forests, 15 species across three estimands and all controls; no primary change')
