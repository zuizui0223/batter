"""Repair PCC7/PCC9 cohorts with existing independently audited mass values."""
from pathlib import Path
import importlib.util,json,hashlib
import numpy as np,pandas as pd
from threadpoolctl import threadpool_limits
HERE=Path(__file__).resolve().parent
def load(name,path,sha):
    b=path.read_bytes();assert hashlib.sha1(b'blob '+str(len(b)).encode()+bytes(1)+b).hexdigest()==sha
    s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
d7=HERE.parent/'mass_directional_response_pcc7'
d9=HERE.parent/'net_observation_rival_pcc9'
m=load('pcc7',d7/'directional.py','30287b0feb317aba8453b4395981eea67c4a8b3a')
q=load('pcc9',d9/'audit.py','4010f800e56758d0193948b946f1d8ba04722e47')
raw,a,K,e=q.source()
p=HERE.parent/'macro_community_fd/wing_call_transfer/functional_layer_manuscript/mass_audit.csv'
b=p.read_bytes();assert hashlib.sha1(b'blob '+str(len(b)).encode()+bytes(1)+b).hexdigest()=='2641250010f576d5c2663113871d3f83277e10c7'
t=pd.read_csv(p);assert not t.species.duplicated().any()
assert set(t[t.flag].species)=={'diclidurus_ingens','peropteryx_leucoptera','peropteryx_macrotis','vampyriscus_brocki'}
assert t.set_index('species').loc['peropteryx_macrotis','analysis_mass_g']==5.4
assert np.allclose(t.loc[~t.flag,'adult_mass_g'],t.loc[~t.flag,'analysis_mass_g'],equal_nan=True)
a2=a.copy();a2['mass']=np.log(a2.species.map(t.set_index('species').analysis_mass_g))
assert np.allclose(a2.loc[~a2.species.isin(t[t.flag].species),'mass'],a.loc[~a.species.isin(t[t.flag].species),'mass'],equal_nan=True)
old7=json.loads((d7/'EXECUTED_SUMMARY.json').read_text())['results']
old9=json.loads((d9/'EXECUTED_SUMMARY.json').read_text())['results']
def compare(x,y):
    keys=['forest','condition','species']
    xx=x.set_index(keys).sort_index();yy=y.set_index(keys).sort_index()
    assert yy.index.isin(xx.index).all()
    common=xx.loc[yy.index]
    assert np.allclose(common[['y','v','mass']],yy[['y','v','mass']],equal_nan=True)
    return dict(removed=[dict(zip(keys,z)) for z in xx.index.difference(yy.index)],unchanged=len(yy),changed_mass=0)
def check(s,w):
    assert all(s[k]==w[k] for k in ['rows','species','forests']),(s,w)
def strip(h):return {k:v for k,v in h.items() if k!='folds'}
def main():
    out={'pcc7':{},'pcc9':{}}
    for tag,joint,minimum,cap in [('primary',False,5,30),('joint',True,5,30),('min10',False,10,30),('cap100',False,5,100)]:
        old,_=m.panel(raw,a,e,joint,minimum,cap)
        new,pre=m.panel(raw,a2,e,joint,minimum,cap)
        check(m.supports(old),old7[tag]['support']['retained'])
        diff=compare(old,new)
        z=dict(old=m.supports(old),new=m.supports(new),membership=diff)
        if diff['removed']:
            traits=['plant']+(['ar','pf'] if joint else [])
            full={k:m.fit(new,new.iloc[0:0],K,tr) for k,tr in [('A',traits),('B',traits+['mass'])]}
            holds={h:m.evaluate(new,K,joint,h) for h in ['one','five']}
            z.update(full=full,holds=holds)
        else:z['unchanged']=True
        out['pcc7'][tag]=z
        print('REPAIR7',tag,json.dumps({**z,'holds':{k:strip(v) for k,v in z.get('holds',{}).items()}},allow_nan=False),flush=True)
    for arm,models in [('effort',{'E0':q.AX,'E1':q.AX+['logeffort']}),('height',{'H0':q.AX,'H1':q.AX+['endpoint'],'H2':q.AX+['relative_endpoint']})]:
        out['pcc9'][arm]={}
        for tag,minimum,cap in [('primary',5,30),('min10',10,30),('cap100',5,100)]:
            old=q.data(raw,a,e,minimum,cap,arm=='height');new=q.data(raw,a2,e,minimum,cap,arm=='height')
            check(m.supports(old),old9[arm][tag]['support'])
            diff=compare(old,new);z=dict(old=m.supports(old),new=m.supports(new),membership=diff)
            if diff['removed']:
                if arm=='height' and (new.forest.nunique()<6 or new.species.nunique()<10):z['stop']='support'
                else:
                    full={k:q.fit(new,new.iloc[0:0],K,q.TRAITS,axes) for k,axes in models.items()}
                    holds={h:q.evaluate(new,K,models,h) for h in (['one','five'] if arm=='effort' else ['one'] if tag=='primary' else [])}
                    z.update(full=full,holds=holds)
                    if arm=='effort':
                        u=new.copy();u.y+=u.logeffort
                        v=q.fit(u,u.iloc[0:0],K,q.TRAITS,q.AX)
                        err=max(abs(v['coefs'][k]['estimate']-full['E0']['coefs'][k]['estimate']) for k in v['coefs'])
                        assert err<1e-6;z['invariance']=err
            else:z['unchanged']=True
            out['pcc9'][arm][tag]=z
            print('REPAIR9',arm,tag,json.dumps({**z,'holds':{k:strip(v) for k,v in z.get('holds',{}).items()}},allow_nan=False),flush=True)
    (HERE/'MASS_REPAIR_RESULT.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('COMPLETE',flush=True)
if __name__=='__main__':
    with threadpool_limits(limits=1):main()
