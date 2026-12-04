"""Separate source/profile and forecast reaggregation; does not import run_fd15."""
import argparse, hashlib, io, json, re, zipfile, itertools
from pathlib import Path
import openpyxl
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent
parser=argparse.ArgumentParser();parser.add_argument('input_dir',type=Path);parser.add_argument('--output',type=Path,default=P/'results');args=parser.parse_args();base=args.input_dir;out=args.output
checks=0;err=0.
def ck(a,b,tol=2e-12):
    global checks,err
    a,b=np.broadcast_arrays(np.asarray(a,float),np.asarray(b,float));x=float(np.max(np.abs(a-b))) if a.size else 0.;assert x<tol,(x,a,b);checks+=a.size;err=max(err,x)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
zpath=base/'fd15-diet-prey-intake.zip';assert sha(zpath)=='8533ee77a012c210054bad6d4566d5d626a9a7de515db501da7f597037a5e077'
z=zipfile.ZipFile(zpath);assert z.testzip() is None
# Independent per-sample order set calculation, all 6 settings, directly from original sheet cells.
from collections import defaultdict,Counter
acc=defaultdict(list);scope_names=['insecta','arthropoda'];methods=['presence','row_incidence','reads']
for fn in ['Bat_Diet_Data.xlsx','Environmental_Insect.xlsx']:
    diet=fn.startswith('Bat');wb=openpyxl.load_workbook(io.BytesIO(z.read(fn)),data_only=True)
    for sh in wb:
        hr=2 if diet else 1;cs=[c for c in range(10,sh.max_column+1) if re.fullmatch('[A-J][0-9]+',str(sh.cell(hr,c).value))]
        if diet:
            leg={sh.cell(r,max(cs)+2).value:sh.cell(r,max(cs)+3).value for r in range(3,sh.max_row+1) if sh.cell(r,max(cs)+2).value is not None}
            ranges=[(a.min_col,a.max_col,int(sh.cell(1,a.min_col).value[-1])) for a in sh.merged_cells.ranges];assert len(ranges) in (1,2)
        for c in cs:
            sample=sh.cell(hr,c).value;prefix=sample[0];ctx=str(next(t for l,h,t in ranges if l<=c<=h)) if diet else prefix;sp=leg[prefix] if diet else '';src='diet' if diet else 'env'
            for scope in scope_names:
                cnt=Counter();reads=Counter()
                for r in range(hr+1,sh.max_row+1):
                    v=sh.cell(r,c).value;assert type(v)==int and v>=0
                    if v>0 and (scope=='arthropoda' or sh.cell(r,2).value=='Insecta'):
                        k=sh.cell(r,3).value;cnt[k]+=1;reads[k]+=v
                assert cnt
                for method,w in [('presence',{k:1 for k in cnt}),('row_incidence',cnt),('reads',reads)]:
                    den=sum(w.values());acc[(scope,method,src,ctx,sp)].append({k:v/den for k,v in w.items()})
pd0=pd.read_csv(out/'profiles.csv',keep_default_na=False);sup=pd.read_csv(out/'support.csv',keep_default_na=False)
for key,g in pd0.groupby(['scope','method','source','context','species']):
    ctx=str(key[3]);key=(*key[:3],ctx,key[4]);ss=acc[key];ck([len(ss)],[sup[(sup.scope==key[0])&(sup.method==key[1])&(sup.source==key[2])&(sup.context.astype(str)==key[3])&(sup.species==key[4])].n.iloc[0]])
    ck(g.fraction.to_numpy(),[sum(p.get(k,0) for p in ss)/len(ss) for k in g.order])
# Reconstruct all forecasts from independent source-derived means; use explicit Euclidean sqrt norm.
f=pd.read_csv(out/'predictions.csv',keep_default_na=False);s=pd.read_csv(out/'species_scores.csv',keep_default_na=False);ps=pd.read_csv(out/'pooled_scores.csv',keep_default_na=False)
for (scope,method),g in f.groupby(['scope','method']):
    ords=sorted(g.order.unique());names=sorted(g.species.unique());vec=lambda k:np.array([np.mean([x.get(o,0) for x in acc[k]]) for o in ords]);D={t:{sp:vec((scope,method,'diet',str(t),sp)) for sp in names} for t in (1,2,3)};E={c:vec((scope,method,'env',c,'')) for c in 'ABC'}
    def clip(p,delta):
        v=np.square(np.clip(np.sqrt(p)+delta,0,None));return v/v.sum() if v.sum() else p
    def losses(y,p):return sum((np.sqrt(y)-np.sqrt(p))**2)/2,sum(abs(y-p))/2
    for (mapping,t),gg in g.groupby(['mapping','period']):
        tr=[j for j in D if j!=t];ss={sp:(D[tr[0]][sp]+D[tr[1]][sp])/2 for sp in names};nn=np.mean(list(ss.values()),axis=0);ep=E[mapping[t-1]];delta=np.sqrt(ep)-sum(np.sqrt(E[mapping[j-1]]) for j in tr)/2
        for (sp,model),h in gg.groupby(['species','model']):
            h=h.set_index('order').loc[ords];v=ss[sp];sr=sum((np.sqrt(D[t][j])-np.sqrt(ss[j]) for j in names if j!=sp),np.zeros(len(ords)))/(len(names)-1)
            pp={'N':nn,'S':v,'M':(nn+v)/2,'R':ep,'B':(ep+v)/2,'E':clip(v,delta),'E_half':clip(v,.5*delta),'C':clip(v,sr),'C_half':clip(v,.5*sr)}[model];yy=D[t][sp];ck(h.pred,pp);ck(h.obs,yy);row=s[(s.scope==scope)&(s.method==method)&(s.mapping==mapping)&(s.period==t)&(s.species==sp)&(s.model==model)].iloc[0];assert str(t) not in str(row.train_periods).split(';');ck([row.H2,row.TV],losses(yy,pp))
        for weighting in ['equal_species','equal_sample']:
            def agg(t):
                ws=np.array([len(acc[(scope,method,'diet',str(t),sp)]) if weighting=='equal_sample' else 1 for sp in names]);return np.average(list(D[t].values()),axis=0,weights=ws)
            yy=agg(t);nn2=(agg(tr[0])+agg(tr[1]))/2;res=sum(np.sqrt(agg(j))-np.sqrt(E[mapping[j-1]]) for j in tr)/2
            for model,pp in {'N':nn2,'R':ep,'H':(nn2+ep)/2,'C':clip(ep,res),'C_half':clip(ep,.5*res)}.items():
                row=ps[(ps.scope==scope)&(ps.method==method)&(ps.mapping==mapping)&(ps.period==t)&(ps.weighting==weighting)&(ps.model==model)].iloc[0];ck([row.H2,row.TV],losses(yy,pp));ck(row.diet_env_H,np.sqrt(losses(yy,ep)[0]))
# Exact earlier atlas roster; no synonym rescue. Add exact prior study overlap census.
assert sha(base/'bat_vertical_fd_FD2.zip')=='82287ee0eebc3529c75611a3313ce35b75e0be57dee29fabf7cf21e85516d7d8';assert sha(base/'global-acoustic-traits-329.zip')=='81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4'
a=zipfile.ZipFile(base/'bat_vertical_fd_FD2.zip');b=zipfile.ZipFile(base/'global-acoustic-traits-329.zip');assert a.testzip() is None and b.testzip() is None;roster=set(np.load(io.BytesIO(a.read('results/relative_profiles_and_fd.npz')),allow_pickle=False)['species']);sound=set(pd.read_csv(io.BytesIO(b.read('candidate_table.csv'))).Species.str.strip().str.lower().str.replace(r'\s+','_',regex=True));names={k[4].lower().replace(' ','_') for k in acc if k[2]=='diet'}
z13=zipfile.ZipFile(base/'bat_vertical_fd_FD13.zip');g13=pd.read_csv(io.BytesIO(z13.read('results/held_group_scores.csv')));old=set(g13.species);common=sorted(names&roster&sound);overlap=sorted(names&old)
result={'status':'PASS_INDEPENDENT_PROFILE_AND_FORECAST_REAGGREGATION_NOT_BIOLOGICAL_VALIDATION','checks':int(checks),'max_abs_error':err,'fd2_exact':sorted(names&roster),'acoustic_exact':sorted(names&sound),'common_exact':common,'FD13A_exact_overlap':overlap,'new_common_vs_FD13A':sorted(set(common)-old),'note':'No actual environmental period key or flight height; no atlas update. Both source scope and forecast identities checked.'}
(out/'audit.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
