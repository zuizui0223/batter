"""python3 pteropodidae.py : prediction made before this run - finger ratio orders height in Old World fruit bats too. Old World captures as a whole (.29, 7 forests, all families) had been seen."""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'../voice_open_v1')); from lib import *; os.chdir(HERE)
S=pd.read_csv('../complete_v1/inputs/surveys.csv'); kk=K_.drop_duplicates('taxon_key').set_index('taxon_key').accepted_key; S['key']=S.taxon_key.map(kk).fillna(S.taxon_key); S=S[(S.family=='Pteropodidae')&(S.method=='capture')]
for lev in(3,4):
    s=S.copy(); s.loc[s.bone_level>lev,'bone']=np.nan; d=s.groupby(['landscape_id','key']).agg(y=('q','mean'),finger=('bone','first'),mass=('mass','first'),wl=('wl','first'),n=('n','sum')).reset_index().rename(columns={'landscape_id':'region'})
    for x,m in(('finger',4),('finger',3),('mass',4),('mass',3),('wl',3)):
        try: r=pool(d,x,minn=m); print('levels 1 to',lev,x,'min species',m,{k:(round(float(v),3) if not isinstance(v,(dict,int)) else v) for k,v in r.items()})
        except Exception as e: print(lev,x,m,'not enough',e)
print(d.sort_values(['region','y']).round(2).to_string())
