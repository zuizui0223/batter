"""PCC8B cross-study trait proxy only; exact true-binomial match."""
from pathlib import Path
import re,json,io
import numpy as np,pandas as pd
import size_analysis as m
HERE=Path(__file__).resolve().parent
BASE=HERE/'intake_artifact'/'source_files'
def binomial(x):
    if not isinstance(x,str):return None
    if not re.fullmatch(r'[A-Z][a-z]+ [a-z][a-z-]+',x):return None
    if x.split()[1] in {'sp','spp','cf','aff','nr','gen','gr','check'}:return None
    return x
def key(g,s):
    if not isinstance(g,str) or not re.fullmatch(r'[A-Z][a-z]+',g):return None
    if not isinstance(s,str):return None
    if ' ' in s:return binomial(s) if s.split(' ')[0]==g else None
    return binomial(g+' '+s)
def main():
    name='Moth_comm_more_diverse_in_understory_than_canopy_tropical_lowland_rainforest_nw_Ecuador__Individuals.csv'
    b=m.verified(BASE/'boettger'/name,'6c46ed0ce49459fc7160aefcee3af8238aef054ccc6b0eb253ceed3260e34b54')
    a=pd.read_csv(io.BytesIO(b),encoding='cp1252',sep=';');assert len(a)==12472 and a.Plot.nunique()==8 and a.Samplecode.nunique()==48
    assert pd.to_numeric(a['count']).eq(1).all()
    assert a.groupby('Samplecode')[['Plot','Date','Stratum']].nunique().eq(1).all().all()
    design=a[['Samplecode','Plot','Date','Stratum']].drop_duplicates()
    assert len(design)==48 and design.groupby(['Plot','Date']).Stratum.nunique().eq(2).all()
    a=a[((a.Family=='Erebidae')&(a.Subfamily=='Arctiinae'))|a.Family.eq('Sphingidae')].copy()
    a['Group']=np.where(a.Family=='Erebidae','Erebidae: Arctiinae','Sphingidae')
    a['binomial']=[key(g,s) for g,s in zip(a.genus,a.species)]
    t=pd.read_excel(io.BytesIO(m.verified(BASE/'diniz'/'moth_traits.xlsx',m.HASH['moth_traits.xlsx'])))
    t['binomial']=t.Species.map(binomial);t=t[t.binomial.notna()&np.isfinite(t.BL_mean)&(t.BL_mean>0)&(t.n>0)].copy()
    assert not t.duplicated(['Group','binomial']).any()
    t['logL']=np.log(t.BL_mean)
    a=a.merge(t[['Group','binomial','BL_mean','logL']],on=['Group','binomial'],how='left',validate='many_to_one')
    a['species']=a.Species_Nr_Families.astype(str);a['plot']=a.Plot
    a['level']=a.Stratum.map({'Understorey':'Understory','Canopy':'Canopy'});assert a.level.notna().all()
    a['polGroup']=a.Group.map({v:k for k,v in m.GROUP.items()})
    support=dict(rows=len(a),exact_binomial_rows=int(a.binomial.notna().sum()),matched=int(a.logL.notna().sum()),matched_taxa=a[a.logL.notna()].binomial.nunique(),trait_binomials=len(t),plots=a['plot'].nunique(),paired_plot_dates=len(design)//2,per_group={str(g):dict(rows=len(x),exact=int(x.binomial.notna().sum()),matched=int(x.logL.notna().sum()),matched_taxa=x[x.logL.notna()].binomial.nunique()) for g,x in a.groupby('Group')})
    # Admission computed without inspecting length values beyond availability.
    panels={}
    for lab,h in [('pooled',a)]+[(k,a[a.polGroup==k]) for k in m.GROUP]:
        sg={}
        for (p,l),z in h.groupby(['plot','level']):
            n=len(z);u=z[z.logL.notna()]
            q=dict(n=n,matched=len(u),coverage=len(u)/n,matched_species=u.binomial.nunique())
            q['eligible']=q['coverage']>=.7 and q['matched']>=10 and q['matched_species']>=3
            sg.setdefault(str(p),{})[str(l)]=q
        admitted=[p for p,v in sg.items() if set(v)==set(m.LEVEL) and all(q['eligible'] for q in v.values())]
        result={'support':sg,'admitted':admitted,'descriptive_gate':len(admitted)>=5,'primary_gate':False}
        if len(admitted)>=5:
            z=h[h['plot'].isin(admitted)].copy()
            # Use true binomial for species-equal and richness calculation. Unmatched rows remain denominator.
            z['species']=z.binomial.fillna(z.species)
            result['result']=m.paired(z,5)
            assert result['result']['eligible']==len(admitted)
        panels[lab]=result
    out=dict(support=support,panels=panels)
    (HERE/'PCC8B_PROXY_RESULT.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('PROXY',json.dumps({k:v for k,v in out.items()},allow_nan=False),flush=True)
if __name__=='__main__':main()
