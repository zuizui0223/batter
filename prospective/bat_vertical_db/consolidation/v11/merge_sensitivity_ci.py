#!/usr/bin/env python3
"""Merge all preassigned v11 CI fits; keep diagnostic failures and exact v10 reuse."""
from __future__ import annotations
import argparse, datetime as dt, hashlib, json, math, os, shutil
from pathlib import Path


def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()


def read(p):return json.loads(Path(p).read_text())
def need(x,msg):
    if not x:raise ValueError(msg)


def publish(src,dst):
    dst.parent.mkdir(parents=True,exist_ok=True)
    if dst.exists():need(sha(src)==sha(dst),'Destination differs: '+str(dst));return
    temporary=dst.with_name(dst.name+'.importing')
    shutil.copyfile(src,temporary)
    try:os.link(temporary,dst)
    except FileExistsError:need(sha(src)==sha(dst),'Concurrent destination differs')
    finally:temporary.unlink(missing_ok=True)


def close_values(a,b):
    if isinstance(a,list):return isinstance(b,list) and len(a)==len(b) and all(close_values(x,y) for x,y in zip(a,b))
    return math.isclose(float(a),float(b),rel_tol=1e-12,abs_tol=1e-12)


def verify_fit(path,job,model,pins,source_hashes,schedule,reuse=False):
    m=read(path);key=f'cv_{model}_{job["tag"]}';npz=path.with_suffix('.npz')
    need(m['fit_key']==key and m['model']==model and m['kind']=='cv' and m['state']=='completed',key+': identity')
    need(m['source_code_sha256']==pins['v10_source_code_sha256'] and m['contract_sha256']==pins['v10_contract_sha256'],key+': producer')
    need(m['posterior_npz']==npz.name and npz.is_file(),key+': posterior file')
    need(sorted(m['train_pair_ids'])==job['train_pair_ids'],key+': training IDs')
    if reuse:need(set(job['test_pair_ids'])<=set(m['test_pair_ids']),key+': reused prediction coverage')
    else:
        for f in ['test_pair_ids','fold_ids','modes']:need(sorted(m[f])==sorted(job[f]),key+': '+f)
    hh={'metadata_sha256':sha(path),'posterior_npz_sha256':sha(npz)}
    need(hh['posterior_npz_sha256']==m['posterior_npz_sha256'],key+': posterior digest')
    for field in hh:need(hh[field]==source_hashes[field],key+': owner '+field)
    need(isinstance(m['diagnostics']['passed'],bool),key+': diagnostics')
    if 'diagnostics_passed' in source_hashes:need(m['diagnostics']['passed']==source_hashes['diagnostics_passed'],key+': diagnostic decision')
    need(all(m[x] is True for x in ['all_29_latent_species','shared_landscape_effect','heldout_outcomes_physically_replaced_by_zero','fresh_warmup']),key+': implementation flags')
    aa=m['attempts'];need(1<=len(aa)<=2 and aa[-1]['diagnostics']==m['diagnostics'],key+': attempts')
    for i,a in enumerate(aa):
        seed=int.from_bytes(hashlib.sha256(('BatV10|'+key+'|attempt'+str(i)).encode()).digest()[:4],'little')%2147483647
        need(a['attempt']==i+1 and a['seed']==seed and a['config']==schedule[i],key+': numerical schedule')
        if i:need(aa[i-1]['diagnostics']['passed'] is False,key+': unplanned retry')
    return {'fit_key':key,**hh,'diagnostics_passed':m['diagnostics']['passed'],'attempts':len(aa),'metadata_source':str(path),'posterior_source':str(npz)},m


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ['design-manifest','v11-dir','ci-artifact-root','v10-result-dir','result-dir']:ap.add_argument('--'+name,type=Path,required=True)
    ap.add_argument('--commit-sha',required=True);ap.add_argument('--run-id',required=True)
    ap.add_argument('--destination-quiescent',action='store_true');a=ap.parse_args()
    need(a.destination_quiescent,'Destination must be quiescent')
    d=read(a.design_manifest);c=read(a.v11_dir/'CONTRACT.json')
    pins={'v11_contract_sha256':sha(a.v11_dir/'CONTRACT.json'),'adapter_sha256':sha(a.v11_dir/'run_sensitivity_ci.py'),'design_manifest_sha256':sha(a.design_manifest),
          'v10_source_code_sha256':c['v10_source_code_sha256'],'v10_contract_sha256':c['v10_contract_sha256'],'requirements_sha256':sha(a.v11_dir/'requirements.txt')}
    for f in ['adapter_sha256','design_manifest_sha256','requirements_sha256']:need(c[f]==pins[f],'Contract pin '+f)
    need(d['models']==['M1','M2'] and d['shards_per_model']==8,'Frozen execution dimension')
    jobs={j['tag']:j for j in d['jobs']};need(len(jobs)==len(d['jobs']),'Unique training tags')
    new={tag:j for tag,j in jobs.items() if j['owner']=='NEW'};old={tag:j for tag,j in jobs.items() if j['owner']=='REUSE'}
    need(len(new)+len(old)==len(jobs),'Unknown owner')
    for tag,j in jobs.items():
        need(tag==hashlib.sha256(('\n'.join(sorted(j['train_pair_ids']))+'\n').encode()).hexdigest()[:16],'Training tag mismatch')
    ff={f['fold_id']:f for f in d['folds']};schedule=c['sampling_schedule']
    paths=sorted(a.ci_artifact_root.rglob('ci_execution_receipt.json'));need(len(paths)==16,'All16 CI receipts are required')
    records=[];receipts=[];identities=set();selected_keys=set()
    for p in paths:
        r=read(p);model,shard=r['model'],r['shard'];identity=(model,shard)
        need(model in ['M1','M2'] and shard in range(8) and identity not in identities,'CI identity')
        identities.add(identity)
        for f,v in pins.items():need(r[f]==v,'CI pin '+f)
        need(str(r['github_run_id'])==str(a.run_id) and r['github_sha']==a.commit_sha,'CI checkout/run identity')
        need(r['integrity_complete'] is True and r['all_assigned_completed'] is True,'CI incomplete')
        need(r['status'] in ['COMPLETE_ALL_DIAGNOSTICS_PASSED','COMPLETE_WITH_NUMERICAL_GATE_FAILURE'],'CI status')
        tags=sorted(new)[shard::8];expected={f'cv_{model}_{tag}' for tag in tags}
        completed={x['fit_key']:x for x in r['completed_fits']}
        need(len(completed)==len(r['completed_fits']) and set(completed)==expected,'CI allocated fit roster')
        fitdir=p.parent/'fits'
        need({q.stem for q in fitdir.glob('*.json')}==expected and {q.stem for q in fitdir.glob('*.npz')}==expected,'Unexpected/missing CI output')
        failed=[]
        for tag in tags:
            key=f'cv_{model}_{tag}';need(key not in selected_keys,'Duplicate fit owner');selected_keys.add(key)
            record,m=verify_fit(fitdir/(key+'.json'),new[tag],model,pins,completed[key],schedule)
            for fold_id in new[tag]['fold_ids']:
                sc=ff[fold_id]['scaling'];actual=m['scaling']
                for name in ['trait_scaling_keys','forest_scaling_landscapes']:need(actual[name]==sc[name],key+': scaling identity')
                for name in ['trait_mean','trait_sd','forest_mean','forest_sd']:need(close_values(actual[name],sc[name]),key+': training scaling')
            record.update(model=model,shard=shard,owner='NEW',ci_receipt_sha256=sha(p));records.append(record)
            if not record['diagnostics_passed']:failed.append(key)
        need(sorted(failed)==sorted(r['diagnostic_failed_fit_keys']),'CI failure roster')
        receipts.append({'model':model,'shard':shard,'path':str(p),'sha256':sha(p)})
    need(identities=={(m,s) for m in ['M1','M2'] for s in range(8)},'CI16 matrix')
    reused=[]
    for tag,job in sorted(old.items()):
        for model in ['M1','M2']:
            key=job['reuse_source_fit_keys'][model]
            record,_=verify_fit(a.v10_result_dir/'fits'/(key+'.json'),job,model,pins,job['reuse_source_files'][model],schedule,reuse=True)
            record.update(owner='REUSE',model=model);reused.append(record)
    need(len(records)==d['counts']['new_model_fits'] and len(reused)==d['counts']['reused_model_fits'],'Final owner count')
    out=a.result_dir;fitout=out/'fits'
    existing={p.stem for p in fitout.glob('*.json')}|{p.stem for p in fitout.glob('*.npz')}
    need(existing<=selected_keys,'Unexpected destination fits')
    for record in records:
        key=record['fit_key'];jp=fitout/(key+'.json');npz=jp.with_suffix('.npz')
        need(jp.exists()==npz.exists(),'Partial existing destination')
        if jp.exists():need(sha(jp)==record['metadata_sha256'] and sha(npz)==record['posterior_npz_sha256'],'Existing destination differs')
    for r in receipts:
        target=out/'ci_receipts'/f'{r["model"]}_shard{r["shard"]}.json'
        need(not target.exists() or sha(target)==r['sha256'],'Existing CI receipt differs before publication')
    for record in records:
        publish(Path(record['posterior_source']),fitout/(record['fit_key']+'.npz'))
        publish(Path(record['metadata_source']),fitout/(record['fit_key']+'.json'))
    for r in receipts:publish(Path(r['path']),out/'ci_receipts'/f'{r["model"]}_shard{r["shard"]}.json')
    failed=[r['fit_key'] for r in records+reused if not r['diagnostics_passed']]
    receipt={'status':'COMPLETE_ALL_DIAGNOSTICS_PASSED' if not failed else 'COMPLETE_WITH_NUMERICAL_GATE_FAILURE','integrity_complete':True,'all_assigned_completed':True,
             'generated_utc':dt.datetime.now(dt.timezone.utc).isoformat(),'receipt_count':16,**pins,'github_run_id':str(a.run_id),'github_sha':a.commit_sha,
             'completed_fits':records,'reused_fits':reused,'diagnostic_failed_fit_keys':failed,'new_model_fits':len(records),'reused_model_fits':len(reused),
             'overwrites':0,'ci_receipts':receipts,'merger_sha256':sha(Path(__file__))}
    out.mkdir(parents=True,exist_ok=True);(out/'merge_receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:receipt[k] for k in ['status','integrity_complete','new_model_fits','reused_model_fits','diagnostic_failed_fit_keys','overwrites']}))


if __name__=='__main__':main()
