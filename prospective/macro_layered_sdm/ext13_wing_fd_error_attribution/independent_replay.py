"""Independent EXT13 reconstruction from original ranges and frozen EXT12 moments.

This module does not import production code or any fitting/optimization module.
It enumerates the unordered pairs in each cell and accumulates pair coefficients
directly, independently of the production matrix-quadratic implementation.
"""
from __future__ import annotations
import argparse, hashlib, io, itertools, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd

REGIONS=("Africa","Australasia","East_Asia","Europe","North_America","South_America")
MODELS=("TAX","PHY")
CLASSES=("BF","BG","WG")
PARTS=("mean","covariance")
MANIFEST_HASH="4b31ec843c6f0cb0b547aec8d89b1b9b8a7abbb621b0fca0b574753597b1c2cd"
ZIP_HASH="1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f"
RANGE_HASH="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8"
ADDITIVE=["pair_opportunity","observed_Q_contribution","mean_gain","covariance_gain","total_gain"]
ADDITIVE += [m+"_"+p+"_Q_contribution" for m in MODELS for p in PARTS]
ADDITIVE += [m+"_signed_loss" for m in MODELS]

def sha(data):return hashlib.sha256(data).hexdigest()

class Review:
    def __init__(self):self.checks=0;self.errors={};self.table_rows={};self.hashes={}
    def yes(self,condition,label):
        self.checks+=1
        if not condition:raise AssertionError(label)
    def close(self,label,x,y):
        a,b=np.asarray(x,float),np.asarray(y,float)
        self.yes(a.shape==b.shape and np.isfinite(a).all() and np.isfinite(b).all(),label+":shape/finite")
        error=np.abs(a-b);bound=np.maximum(1e-9,1e-9*np.maximum(np.abs(a),np.abs(b)))
        maximum=float(np.max(error,initial=0))
        self.errors[label]=max(maximum,self.errors.get(label,0))
        self.yes(bool(np.all(error<=bound)),label+":error="+str(maximum))
    def table(self,label,expected,actual,keys,columns=None):
        self.yes(not expected.duplicated(keys).any() and not actual.duplicated(keys).any(),label+":unique keys")
        e=expected.set_index(keys).sort_index();a=actual.set_index(keys).sort_index()
        self.yes(e.index.equals(a.index),label+":exact keys")
        columns=columns or e.columns.tolist()
        self.yes(set(columns)<=set(a.columns),label+":columns")
        for col in columns:
            if pd.api.types.is_numeric_dtype(e[col]):self.close(label+"/"+col,e[col],a[col])
            else:self.yes(e[col].astype(str).equals(a[col].astype(str)),label+"/"+col+":literal values")
        self.table_rows[label]=len(e)

def run(source,range_zip,production):
    audit=Review()
    manifest_bytes=(source/"release_manifest.json").read_bytes()
    audit.yes(sha(manifest_bytes)==MANIFEST_HASH,"original manifest hash")
    manifest=json.loads(manifest_bytes);pins={x['path']:x for x in manifest['files']}
    def original(name):
        b=(source/name).read_bytes();p=pins[name]
        audit.yes(len(b)==p['bytes'] and sha(b)==p['sha256'],'original hash '+name)
        if name.endswith('.npz'):
            with zipfile.ZipFile(io.BytesIO(b)) as z:audit.yes(z.testzip() is None,'original NPZ CRC '+name)
        audit.hashes[name]=sha(b)
        return b
    def ocsv(name):return pd.read_csv(io.BytesIO(original(name)),compression='gzip' if name.endswith('.gz') else None,float_precision='round_trip')
    old=ocsv('primary_cell_predictions.csv.gz').sort_values('parent_id').reset_index(drop=True)
    sp=ocsv('measured_species.csv');old_blocks=ocsv('block_scores.csv');old_regions=ocsv('region_scores.csv')
    old_result=json.loads(original('result.json'));old_review=json.loads(original('independent_review.json'))
    for name in ['support_plan.json','source_receipts.json','fitted_models.json','held_species_predictions.csv']:
        original(name)
    prod_manifest=json.loads((production/'output_manifest.json').read_text())
    def pcsv(name):
        b=(production/name).read_bytes();pin=prod_manifest['files'][name]
        audit.yes(len(b)==pin['bytes'] and sha(b)==pin['sha256'],'output hash '+name)
        return pd.read_csv(io.BytesIO(b),compression='gzip' if name.endswith('.gz') else None,float_precision='round_trip')
    rb=range_zip.read_bytes();audit.yes(sha(rb)==ZIP_HASH,'range archive hash')
    with zipfile.ZipFile(io.BytesIO(rb)) as z:
        audit.yes(z.testzip() is None,'range archive CRC')
        names=[n for n in z.namelist() if n.rsplit('/',1)[-1]=='all_bat_range_cache.npz']
        audit.yes(len(names)==1,'unique range member');raw=z.read(names[0])
    audit.yes(sha(raw)==RANGE_HASH,'range NPZ hash')
    ranges=dict(np.load(io.BytesIO(raw),allow_pickle=False))
    audit.yes(tuple(ranges['shape'])==(142,360) and int(ranges['epsg'])==6933,'native grid')
    full=np.unpackbits(ranges['packed'],axis=1,count=51120).astype(bool)
    lookup={s:i for i,s in enumerate(ranges['names'])};sp_lookup={s:i for i,s in enumerate(sp.species)}
    indices=np.array([lookup[s] for s in sp.species])
    audit.yes(np.array_equal(sp.family,ranges['family'][indices]) and np.array_equal(sp.genus,ranges['genus'][indices]),'source taxonomy')
    audit.yes(len(old)==7976 and len(sp)==264 and old.parent_id.is_unique,'fixed support')
    incidence=full[indices][:,old.parent_id.to_numpy(int)].T
    audit.yes(np.array_equal(incidence.sum(1),old.known_n) and incidence.any(0).sum()==243,'all cell measured masks')
    cells=[];pairs=[];species_rows=[];secondary=[]
    for region in REGIONS:
        mo=dict(np.load(io.BytesIO(original('held_moments_'+region+'.npz')),allow_pickle=False))
        held_indices=np.array([sp_lookup[s] for s in mo['names']]);tax=sp.iloc[held_indices].reset_index(drop=True)
        nf=len(tax);ii,jj=np.triu_indices(nf,1);n_pairs=len(ii)
        pair_position=np.full((nf,nf),-1,int);pair_position[ii,jj]=np.arange(n_pairs)
        family=tax.family.to_numpy();genus=tax.genus.to_numpy()
        pair_class=np.where(family[ii]!=family[jj],'BF',np.where(genus[ii]!=genus[jj],'BG','WG'))
        audit.yes(np.all((genus[ii]!=genus[jj]) | (family[ii]==family[jj])),'genus nesting')
        scale_mean=mo['mean_log_scale'];scale_sd=mo['sd_log_scale']
        z=(np.log(tax[['AR','WL_N_m2']].to_numpy())-scale_mean)/scale_sd
        observed_distance=np.square(z[ii]-z[jj]).sum(1)
        dist={};mean={};per_species_error={}
        for model in MODELS:
            mean[model]=(mo[model+'_mean_log']-scale_mean)/scale_sd
            c=mo[model+'_row_covariance'];s=mo[model+'_axis_covariance_log']/np.outer(scale_sd,scale_sd)
            dist[model]=np.column_stack([np.square(mean[model][ii]-mean[model][jj]).sum(1),np.trace(s)*(np.diag(c)[ii]+np.diag(c)[jj]-2*c[ii,jj])])
            per_species_error[model]=np.square(mean[model]-z).sum(1)/2
        selected=old.range_window.eq(region).to_numpy();local=old.loc[selected]
        local_incidence=incidence[selected][:,held_indices]
        audit.yes(np.array_equal(local_incidence.sum(1),local.known_n),'held species cell coverage '+region)
        block_counts=local.block8.value_counts().to_dict();nblocks=len(block_counts)
        opportunity=np.zeros(n_pairs);coeff=np.zeros(n_pairs);co_cells=np.zeros(n_pairs,int)
        losscoef={m:np.zeros(n_pairs) for m in MODELS};u=np.zeros(nf)
        region_cells=[]
        for cursor,(_,oldrow) in enumerate(local.iterrows()):
            present=np.flatnonzero(local_incidence[cursor]);k=len(present)
            ab=np.array(list(itertools.combinations(present,2)),dtype=int)
            pos=pair_position[ab[:,0],ab[:,1]]
            pw=2/k**2;w=1/nblocks/block_counts[oldrow.block8]
            out={key:oldrow[key] for key in ['parent_id','row','col','block8','mapped_richness','known_n','wing_coverage']}
            out.update(region=region,region_cell_weight=w,observed_Q=float(pw*observed_distance[pos].sum()))
            for group in CLASSES:
                qpos=pos[pair_class[pos]==group]
                out[group+'_opportunity']=pw*len(qpos)
                out[group+'_observed_Q']=float(pw*observed_distance[qpos].sum())
            for model in MODELS:
                for channel,part in enumerate(PARTS):
                    out[model+'_'+part+'_Q']=float(pw*dist[model][pos,channel].sum())
                    for group in CLASSES:
                        qpos=pos[pair_class[pos]==group]
                        out[model+'_'+group+'_'+part+'_Q']=float(pw*dist[model][qpos,channel].sum())
                out[model+'_Q']=out[model+'_mean_Q']+out[model+'_covariance_Q']
                error=out[model+'_Q']-out['observed_Q'];out[model+'_error']=error;out[model+'_squared_error']=error**2
                for group in CLASSES:
                    out[model+'_'+group+'_Q']=out[model+'_'+group+'_mean_Q']+out[model+'_'+group+'_covariance_Q']
                    bias=out[model+'_'+group+'_Q']-out[group+'_observed_Q']
                    out[model+'_'+group+'_bias']=bias;out[model+'_'+group+'_signed_loss']=bias*error
                error_vectors=(mean[model]-z)[present];centroid=error_vectors.mean(0)
                out[model+'_trait_point_MSE']=float(np.square(error_vectors).mean())
                out[model+'_trait_centroid_MSE']=float(np.square(centroid).mean())
                out[model+'_trait_centered_MSE']=float(np.square(error_vectors-centroid).mean())
                losscoef[model][pos]+=w*pw*error
            factor=out['TAX_error']+out['PHY_error'];out['error_sum_factor']=factor
            out['total_gain']=out['TAX_squared_error']-out['PHY_squared_error']
            for group in CLASSES:
                for part in PARTS:out[group+'_'+part+'_gain']=(out['TAX_'+group+'_'+part+'_Q']-out['PHY_'+group+'_'+part+'_Q'])*factor
                out[group+'_total_gain']=out[group+'_mean_gain']+out[group+'_covariance_gain']
            co_cells[pos]+=1;opportunity[pos]+=w*pw;coeff[pos]+=w*pw*factor;u[present]+=w/k
            cells.append(out);region_cells.append(out)
        frame=pd.DataFrame(region_cells);active=local_incidence.any(0)
        audit.close('region cell-induced weight sum',u.sum(),1)
        regional_pairs=[]
        for pos in np.flatnonzero(co_cells):
            i,j=ii[pos],jj[pos];ia,ib=sorted([i,j],key=lambda q:str(tax.species.iloc[q]))
            row={'region':region,'species_a':tax.species.iloc[ia],'species_b':tax.species.iloc[ib],
                 'family_a':family[ia],'family_b':family[ib],'genus_a':genus[ia],'genus_b':genus[ib],
                 'pair_class':pair_class[pos],'co_mapped_cells':int(co_cells[pos]),'pair_opportunity':opportunity[pos],
                 'gain_coefficient':coeff[pos],'observed_distance':observed_distance[pos],
                 'observed_Q_contribution':opportunity[pos]*observed_distance[pos]}
            for model in MODELS:
                for channel,part in enumerate(PARTS):
                    row[model+'_'+part+'_distance']=dist[model][pos,channel]
                    row[model+'_'+part+'_Q_contribution']=opportunity[pos]*dist[model][pos,channel]
                row[model+'_signed_loss']=losscoef[model][pos]*(dist[model][pos].sum()-observed_distance[pos])
            for channel,part in enumerate(PARTS):
                delta=dist['TAX'][pos,channel]-dist['PHY'][pos,channel]
                row['delta_'+part+'_distance']=delta;row[part+'_gain']=coeff[pos]*delta
            row['total_gain']=row['mean_gain']+row['covariance_gain'];pairs.append(row);regional_pairs.append(row)
        for model in MODELS:
            w=frame.region_cell_weight.to_numpy()
            secondary.append({'scope':region,'model':model,'active_species':int(active.sum()),
                'equal_active_species_MSE':float(per_species_error[model][active].mean()),
                'cell_induced_species_MSE':float(u@per_species_error[model]),
                'cell_point_MSE':float(w@frame[model+'_trait_point_MSE']),
                'cell_centroid_MSE':float(w@frame[model+'_trait_centroid_MSE']),
                'cell_centered_MSE':float(w@frame[model+'_trait_centered_MSE'])})
        for j in np.flatnonzero(active):
            row={'region':region,'species':tax.species.iloc[j],'family':family[j],'genus':genus[j],'cell_induced_weight':u[j]}
            for model in MODELS:
                row[model+'_point_MSE']=per_species_error[model][j];row[model+'_induced_point_loss']=u[j]*per_species_error[model][j]
            species_rows.append(row)
    cells=pd.DataFrame(cells);pairs=pd.DataFrame(pairs);species_weights=pd.DataFrame(species_rows)
    audit.table('cell_decomposition',cells,pcsv('cell_decomposition.csv.gz'),['parent_id'])
    audit.table('regional_pairs',pairs,pcsv('regional_pair_contributions.csv.gz'),['region','species_a','species_b'])
    # Reconstruct every block and region/global summary from independently enumerated cell values.
    metadata={'parent_id','row','col','region','block8','mapped_richness','known_n','wing_coverage','region_cell_weight'}
    nums=[c for c in cells if c not in metadata]
    block_rows=[];summary_rows=[]
    for region in REGIONS:
        local=cells[cells.region.eq(region)]
        for block,sub in local.groupby('block8'):
            row={'region':region,'block8':block,'cells':len(sub),'wing_coverage':sub.wing_coverage.mean()}
            row.update(sub[nums].mean().to_dict());block_rows.append(row)
        weight=local.region_cell_weight.to_numpy()
        row={'scope':region,'cells':len(local),'blocks8':local.block8.nunique(),'mapped_pairs':int(pairs.region.eq(region).sum())}
        row.update({col:float(weight@local[col].to_numpy()) for col in ['wing_coverage']+nums});summary_rows.append(row)
    regional_summaries=pd.DataFrame(summary_rows)
    global_row={'scope':'global','cells':len(cells),'blocks8':sum(x['blocks8'] for x in summary_rows),'mapped_pairs':len(pairs[['species_a','species_b']].drop_duplicates())}
    global_row.update(regional_summaries[['wing_coverage']+nums].mean().to_dict());summary_rows.append(global_row)
    blocks=pd.DataFrame(block_rows);summaries=pd.DataFrame(summary_rows)
    audit.table('blocks',blocks,pcsv('block_decomposition.csv'),['region','block8'])
    audit.table('regional_global',summaries,pcsv('region_global_decomposition.csv'),['scope'])
    for model in MODELS:
        audit.table('EXT12_block_baseline_'+model,blocks.rename(columns={model+'_squared_error':model+'_MSE'})[['region','block8',model+'_MSE']],old_blocks[old_blocks.arm.eq('primary')],["region","block8"])
        audit.table('EXT12_region_baseline_'+model,regional_summaries.rename(columns={'scope':'region',model+'_squared_error':model+'_MSE'})[['region',model+'_MSE']],old_regions[old_regions.arm.eq('primary')],['region'])
        audit.close('EXT12_global_'+model,global_row[model+'_squared_error'],old_result['aggregate_scores']['primary'][model]['MSE'])
    pairkeys=['species_a','species_b','family_a','family_b','genus_a','genus_b','pair_class']
    gp=pairs.groupby(pairkeys)[ADDITIVE].sum()/6
    gp['regions']=pairs.groupby(pairkeys).region.nunique();gp['co_mapped_cells']=pairs.groupby(pairkeys).co_mapped_cells.sum();gp=gp.reset_index()
    audit.table('global_pairs',gp,pcsv('global_pair_contributions.csv.gz'),['species_a','species_b'])
    # Endpoint sums use dictionaries instead of the production endpoint-frame merge.
    accum={};byclass={};partners={}
    for p in pairs.to_dict('records'):
        for end,other in [('a','b'),('b','a')]:
            key=(p['region'],p['species_'+end],p['family_'+end],p['genus_'+end])
            accum.setdefault(key,np.zeros(len(ADDITIVE)));byclass.setdefault(key+(p['pair_class'],),np.zeros(len(ADDITIVE)))
            values=np.array([p[col] for col in ADDITIVE])/2
            accum[key]+=values;byclass[key+(p['pair_class'],)]+=values;partners.setdefault(key,set()).add(p['species_'+other])
    sk=['region','species','family','genus']
    species=pd.DataFrame([{**dict(zip(sk,key)),**dict(zip(ADDITIVE,values)),'mapped_partners':len(partners[key])} for key,values in accum.items()]).merge(species_weights,on=sk,validate='one_to_one')
    species_class=pd.DataFrame([{**dict(zip(sk+['pair_class'],key)),**dict(zip(ADDITIVE,values))} for key,values in byclass.items()])
    global_species=species.groupby(sk[1:])[ADDITIVE+['cell_induced_weight']+[m+'_induced_point_loss' for m in MODELS]].sum().div(6).reset_index()
    global_species_class=species_class.groupby(sk[1:]+['pair_class'])[ADDITIVE].sum().div(6).reset_index()
    audit.table('regional_species',species,pcsv('regional_species_contributions.csv.gz'),sk)
    audit.table('global_species',global_species,pcsv('global_species_contributions.csv.gz'),sk[1:])
    audit.table('regional_species_class',species_class,pcsv('regional_species_class_contributions.csv.gz'),sk+['pair_class'])
    audit.table('global_species_class',global_species_class,pcsv('global_species_class_contributions.csv.gz'),sk[1:]+['pair_class'])
    secondary=pd.DataFrame(secondary)
    for model in MODELS:
        sub=secondary[secondary.model.eq(model)]
        row={'scope':'global','model':model,'active_species':243}
        row.update(sub.drop(columns=['scope','model','active_species']).mean().to_dict());secondary=pd.concat([secondary,pd.DataFrame([row])],ignore_index=True)
        audit.close('source_equal_species_global_'+model,row['equal_active_species_MSE'],old_review['species_mean_prediction_diagnostic']['equal_region_MSE'][model])
    audit.table('point_prediction_diagnostics',secondary,pcsv('species_prediction_diagnostics.csv'),['scope','model'])
    class_rows=[]
    for rec in summary_rows:
        pp=gp if rec['scope']=='global' else pairs[pairs.region.eq(rec['scope'])]
        for cl in CLASSES:
            row={'scope':rec['scope'],'pair_class':cl,'mapped_pairs':int(pp.pair_class.eq(cl).sum()),'opportunity':rec[cl+'_opportunity'],'observed_Q':rec[cl+'_observed_Q']}
            for part in ['mean','covariance','total']:row[part+'_gain']=rec[cl+'_'+part+'_gain']
            for model in MODELS:
                for term in ['mean_Q','covariance_Q','Q','bias','signed_loss']:row[model+'_'+term]=rec[model+'_'+cl+'_'+term]
            class_rows.append(row)
    audit.table('class_decomposition',pd.DataFrame(class_rows),pcsv('class_decomposition.csv'),['scope','pair_class'])
    maxerr=max(audit.errors.values())
    return {'stage':'B59-EXT13','status':'PASS','method':'Independent unordered-pair enumeration within each cell; original range ZIP + observed raw traits + frozen EXT12 raw moments; no production imports or model fitting',
        'independent_script_sha256':sha(Path(__file__).read_bytes()),'checks':audit.checks,'max_absolute_discrepancy':maxerr,
        'absolute_tolerance':1e-9,'relative_tolerance':1e-9,'tolerance_rule':'max(absolute,relative*max(abs(a),abs(b)))',
        'table_rows_verified':audit.table_rows,'max_errors_by_check':audit.errors,'original_member_hashes':audit.hashes,
        'input_range_zip_sha256':ZIP_HASH,'input_range_member_sha256':RANGE_HASH,
        'primary_cells':len(cells),'regional_pairs':len(pairs),'global_pairs':len(gp),'active_species':len(global_species),
        'global_signed_gain':float(global_row['total_gain']),
        'exports_note':'Native grid, complete file manifest and deterministic top-five ranks are checked by the separate export reviewer.'}

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ext12-source',type=Path,required=True);parser.add_argument('--range-zip',type=Path,required=True)
    parser.add_argument('--production',type=Path,required=True);parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    try:result=run(args.ext12_source,args.range_zip,args.production)
    except Exception as e:
        args.out.write_text(json.dumps({'status':'FAILURE','type':type(e).__name__,'message':str(e)},indent=2)+'\n');raise
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in {'max_errors_by_check','original_member_hashes'}},indent=2))
