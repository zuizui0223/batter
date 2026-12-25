from joint import *
a=pd.read_csv(HERE.parent/'meta_v1/inputs/surveys.csv').rename(columns=dict(bone='lr',voice='lb',invertebrate_diet='inv',family='fam'))
a=a[~a.landscape_id.isin(['Greensboro','Morro_do_Elefante'])&~a.high_duty&~a.panel_id.str.contains('A[+]:erasmy|A:Madre_Selva_2012')].copy()
a.lr=a.lr.fillna(a.taxon_key.map(digits))
a['O']=a.landscape_id.map(E)
for l,g in [('capture',a[a.method=='capture']),('phyllo',a[(a.method=='capture')&(a.fam=='Phyllostomidae')]),('audio',a[(a.method=='acoustic')&(a.inv>=90)])]:
 h=g.dropna(subset=cols);h=h[h.groupby('panel_id').taxon_key.transform('size')>=3]
 print(l,set(h.landscape_id)-set(d.landscape_id),h.landscape_id.nunique(),h.taxon_key.nunique())
 for m in ['base','guild','env']:fit(g,l,m)
 fit(g[g.landscape_id!='Tolima'],l,'noTolima')
q=pd.DataFrame(rows);q.to_csv(H/'comparison.csv',index=False)
print(q[q.term.isin(['digit','narrow','narrow:open'])&q.model.isin(['base','guild','noTolima','env'])].iloc[:,:9].round(3).to_string(index=False))
