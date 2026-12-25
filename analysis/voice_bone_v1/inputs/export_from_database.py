exec(open('_core.py').read().split("SETS={")[0])
O='/home/claude/push/voice_bone_v1/inputs/'
sv=['panel_id','landscape_id','method','taxon_key','lower','upper','r','n','u','q']
D[sv].to_csv(O+'surveys.csv',index=False)
ALL.assign(taxon_key=ALL.taxon_key)[['panel_id','landscape_id','method','taxon_key','lower','upper','r','n']].to_csv(O+'all_counts.csv',index=False)
t=pd.read_sql("select concept_key,taxon_key,layer_rank,count from int_default_frame_v9 where tier='A' and landscape_id='Tolima'",db); t['k']=t.concept_key.fillna(t.taxon_key).map(old); w=t.pivot_table(index='k',columns='layer_rank',values='count',aggfunc='sum',fill_value=0); w.columns=['lower','upper']; w=w[(w.lower+w.upper>=5)&w.index.str.match(r'^[a-z]+_[a-z]+$')].reset_index().rename(columns={'k':'taxon_key'}); w.to_csv(O+'tolima.csv',index=False)
sp=D.drop_duplicates('taxon_key').set_index('taxon_key')[['lr','rsrc','lb','lp','inv','fam','g','hdc','guild','dur','mass','fa','ar','wl']]
ex=[k for k in w.taxon_key if k not in sp.index]; e=pd.DataFrame(index=ex); e['lr']=np.log(pd.Series(ex,ex).map(R)); e['rsrc']=pd.Series(ex,ex).map(src); e['fam']=pd.Series(ex,ex).map(fam).fillna(pd.Series([gf.get(k.split('_')[0]) for k in ex],ex)); e['g']=['fruit' if k.split('_')[0] in fr else 'nectar' if k.split('_')[0] in ne else 'animal' for k in ex]
sp=pd.concat([sp,e]); sp.index.name='taxon_key'; sp.reset_index().to_csv(O+'species.csv',index=False)
fam.rename('family').rename_axis('taxon_key').reset_index().to_csv(O+'family_species.csv',index=False); gf.rename('family').rename_axis('genus').reset_index().to_csv(O+'family_genus.csv',index=False)
np.savez_compressed(O+'phylogeny_mean20.npz',names=np.array(names,dtype=str),K=K); print(len(D),len(sp),len(ALL),K.shape)
