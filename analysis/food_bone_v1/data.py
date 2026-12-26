"""shared inputs: plant food records of fruit-eating Phyllostomidae and finger ratio"""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'../voice_open_v1')); from lib import *; os.chdir(HERE)
DB='../../database/tables/'; tr=pd.read_csv(DB+'traits.csv.gz').set_index('accepted_key'); fam=pd.read_csv(DB+'species.csv.gz').set_index('accepted_key').family; dg=pd.read_csv('../digit_decomposition_v1/traits_direct.csv').set_index('accepted_key')
F=pd.read_csv(DB+'food_links.csv.gz',low_memory=False); F=F[F.food_kind.isin(['plant','plant, fruit','plant, seed'])&F.food.notna()].copy()
F['bin']=F.food.str.strip().str.extract(r'^([A-Z][a-z]+ [a-z][a-z-]+)(?:\s|$)')[0]; F=F[F.bin.notna()&~F.bin.str.split().str[1].isin(['sp','spp','cf','aff','indet','unknown'])]; F['gen']=F.bin.str.split().str[0]
F=F[(F.accepted_key.map(fam)=='Phyllostomidae')&(F.accepted_key.map(tr.foraging_group)=='fruit')]
bone=dg.ratio.dropna(); mass=np.log(tr.mass_g.dropna())
F['st']=F.study.fillna(F.source).str.strip().str.lower(); F['site']=F.locality.astype(str).str.strip().str.lower(); F['panel']=F.st+' | '+F.site
def panels(col='bin',minsp=4,minfood=3,only_named=True):
    f=F[F.locality.notna()] if only_named else F; out={}
    for p,h in f.groupby('panel'):
        s=h.groupby('accepted_key')[col].agg(set); s=s[(s.map(len)>=minfood)&s.index.isin(bone.index)]
        if len(s)>=minsp: out[p]=s.to_dict()
    return out
