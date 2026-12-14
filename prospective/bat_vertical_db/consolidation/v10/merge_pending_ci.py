#!/usr/bin/env python3
"""Import the frozen96 local CV owners and44 CI owners without substitutions.

All sources and existing destination files are validated before any write.
Completed diagnostic failures are preserved. The destination must be quiescent.
"""
from __future__ import annotations
import argparse, collections, csv, datetime as dt, hashlib, json
from pathlib import Path
from run_cv_shard import FROZEN_SOURCE_SHA, FROZEN_CONTRACT_SHA, sha, require, copy_identical_or_new

HERE = Path(__file__).resolve().parent
PENDING_SHA = '01f3bb58d0921e1c54dc08331d75ab1e8316c416b36005b5d1e568896c9fe1d8'
INPUT_PINS = {
 'capture_gedi_core_n5.csv':'e448ce0dc2bcd09f0db34c19de875e7ce3136cdba9262da226bb9e5ced35b80d',
 'fold_membership_and_train_scaling.json':'a3df3737feb1dd5f50dc29ba9cda763f1f89d83882e7d72f6303926d2bf9fc24',
 'fold_support.csv':'02dd59cc63b8774820a24d22d8ac0fdba4f8c739a96fefd8d3f3df8f3c366b85'}
FIELDS = ['train_pair_ids','test_pair_ids','fold_ids','modes']


def load(path): return json.loads(Path(path).read_text())


def canonical_jobs(inp):
    for name, digest in INPUT_PINS.items(): require(sha(inp/name)==digest, 'Input pin differs: '+name)
    core=list(csv.DictReader((inp/'capture_gedi_core_n5.csv').open()))
    ids=[r['pair_id'] for r in core]; require(len(ids)==len(set(ids))==99, 'Frozen99-row core required')
    support={r['fold_id']:r for r in csv.DictReader((inp/'fold_support.csv').open())}
    groups={}
    for fold in load(inp/'fold_membership_and_train_scaling.json'):
        info=support[fold['fold_id']]
        if info['cohort']!='capture_gedi_core_n5' or not fold['support_eligible']: continue
        train=sorted(fold['train_pair_ids'])
        tag=hashlib.sha256(('\n'.join(train)+'\n').encode()).hexdigest()[:16]
        job=groups.setdefault(tag,dict(tag=tag,train_pair_ids=train,test_pair_ids=set(),fold_ids=[],modes=set()))
        job['test_pair_ids'].update(fold['test_pair_ids']);job['fold_ids'].append(fold['fold_id']);job['modes'].add(info['mode'])
    for job in groups.values():
        for field in FIELDS: job[field]=sorted(job[field])
    require(len(groups)==28, 'Exactly28 canonical training sets required')
    return ids,groups


def same_job(actual, expected, label):
    for field in FIELDS: require(sorted(actual[field])==sorted(expected[field]), label+': canonical '+field+' differs')


def validate_pair(path, key, job, expected_hashes=None):
    metadata=load(path);posterior=path.parent/(key+'.npz')
    require(metadata['state']=='completed' and metadata['fit_key']==key, key+': incomplete or wrong identity')
    require(metadata['model']==key.split('_',2)[1] and metadata['kind']==key.split('_',1)[0], key+': model/kind differs')
    require(metadata['source_code_sha256']==FROZEN_SOURCE_SHA and metadata['contract_sha256']==FROZEN_CONTRACT_SHA, key+': producer pins differ')
    require(metadata['posterior_npz']==key+'.npz' and posterior.is_file(), key+': posterior missing or path differs')
    require(isinstance(metadata['diagnostics']['passed'],bool), key+': missing diagnostic decision')
    same_job(metadata,job,key)
    hashes={'metadata_sha256':sha(path),'posterior_npz_sha256':sha(posterior)}
    require(hashes['posterior_npz_sha256']==metadata['posterior_npz_sha256'], key+': posterior digest differs')
    if expected_hashes:
        for field in hashes: require(hashes[field]==expected_hashes[field], key+': frozen owner '+field+' differs')
        if 'diagnostics_passed' in expected_hashes: require(metadata['diagnostics']['passed']==expected_hashes['diagnostics_passed'], key+': diagnostic flag differs from owner receipt')
    return dict(fit_key=key,metadata_path=path,posterior_path=posterior,diagnostics_passed=metadata['diagnostics']['passed'],**hashes)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ['input-dir','source-result-dir','worker-root','ci-artifact-root','destination-result-dir']:
        ap.add_argument('--'+name,type=Path,required=True)
    ap.add_argument('--destination-quiescent',action='store_true')
    args=ap.parse_args()
    require(args.destination_quiescent,'A quiescent destination must be explicitly asserted')
    inp,source,workers,ci,out=[getattr(args,n).resolve() for n in ['input_dir','source_result_dir','worker_root','ci_artifact_root','destination_result_dir']]
    manifest_path=HERE/'pending_ci_manifest.json'
    require(sha(manifest_path)==PENDING_SHA,'Frozen pending-ownership manifest changed')
    pending=load(manifest_path)
    require(pending['source_code_sha256']==sha(HERE/'run_models.py')==FROZEN_SOURCE_SHA,'Frozen producer changed')
    require(pending['contract_sha256']==sha(HERE/'CONTRACT.json')==FROZEN_CONTRACT_SHA,'Frozen contract changed')
    require(sha(HERE/'requirements.txt')==pending['requirements_sha256'],'Requirements changed')
    ids,jobs=canonical_jobs(inp)
    job_manifest_path=source/'job_manifest.json'
    require(sha(job_manifest_path)==pending['canonical_job_manifest_sha256'],'Source canonical manifest changed')
    source_jobs={j['tag']:j for j in load(job_manifest_path)['jobs']}
    require(set(source_jobs)==set(jobs),'Source canonical job roster differs')
    for tag in jobs: same_job(source_jobs[tag],jobs[tag],'source job '+tag)
    all_cv={f'cv_M{m}_{tag}' for m in range(5) for tag in jobs}
    local={key: (model,h) for model,records in pending['local_completed_fit_files'].items() for key,h in records.items()}
    ci_keys={f'cv_{model}_{tag}' for model,tags in pending['pending_by_model'].items() for tag in tags}
    require(len(local)==pending['local_completed_cv_count']==96 and len(ci_keys)==pending['pending_cv_count']==44,'Frozen96/44 ownership counts differ')
    require(set(local).isdisjoint(ci_keys) and set(local)|ci_keys==all_cv and pending['canonical_cv_count']==140,'Owners must partition all140 CV fits')
    require(set(pending['pending_by_model'])=={'M1','M2','M3','M4'},'Expected4 pending model rosters')
    for tags in pending['pending_by_model'].values(): require(len(tags)==len(set(tags)),'Duplicate pending tags')
    # Fail before source copying when artifacts are missing or an extra receipt exists.
    receipt_paths=sorted(ci.rglob('ci_execution_receipt.json')) if ci.is_dir() else []
    require(len(receipt_paths)==8,'Exactly8 completed model-by-chunk CI receipts are required; artifacts missing or unexpected')
    owners={};full_hashes={}
    full_job=dict(train_pair_ids=ids,test_pair_ids=ids,fold_ids=[],modes=[])
    for m in range(5):
        key=f'full_M{m}_all99';path=source/'fits'/(key+'.json')
        require(sha(path)==pending['prerequisite_metadata_sha256'][path.name],key+': original full metadata changed')
        item=validate_pair(path,key,full_job);require(item['diagnostics_passed'],key+': full gate failed')
        item['owner']='original_full_fit';owners[key]=item;full_hashes[key]=item
    auxiliary=[]
    for name,field in [('prior_predictive.json','prior_predictive_sha256'),('runtime.json','runtime_sha256')]:
        require(sha(source/name)==pending[field],name+': original prerequisite changed');auxiliary.append(source/name)
    auxiliary.append(job_manifest_path)
    for model in ['M0','M1','M2','M3','M4']:
        folder=workers/f'v10_model_{model[1:]}'/'fits'
        expected=set(pending['local_completed_fit_files'][model])
        require({p.stem for p in folder.glob('cv_*.json')}==expected,model+': local completed owner roster changed')
        for key in sorted(expected):
            require(key.startswith('cv_'+model+'_'),key+': wrong local model owner')
            item=validate_pair(folder/(key+'.json'),key,jobs[key.split('_',2)[2]],local[key][1])
            item['owner']='frozen_local_worker';item['worker']=model;owners[key]=item
    seen_chunks=set();seen_ci=set();ci_receipts=[]
    for path in receipt_paths:
        r=load(path);model,chunk=r['model'],r['chunk'];identity=(model,chunk)
        require(model in pending['pending_by_model'] and chunk in (0,1) and identity not in seen_chunks,'Unexpected or duplicate CI model/chunk')
        seen_chunks.add(identity);ordered=sorted(pending['pending_by_model'][model]);tags=ordered[chunk::2]
        expected={f'cv_{model}_{tag}' for tag in tags}
        require(r['chunks_per_model']==2 and r['all_pending_model_tags']==ordered and r['selected_tags']==tags,'CI partition differs')
        require(len(r['selected_fit_keys'])==len(expected) and set(r['selected_fit_keys'])==expected,'CI fit roster differs')
        require(r['pending_manifest_sha256']==PENDING_SHA and r['source_code_sha256']==FROZEN_SOURCE_SHA and r['contract_sha256']==FROZEN_CONTRACT_SHA,'CI ownership/producer pins differ')
        require(r['wrapper_sha256']==sha(HERE/'run_pending_ci.py') and r['requirements_sha256']==pending['requirements_sha256'],'CI wrapper/requirements differ')
        require(r['prior_predictive_sha256']==pending['prior_predictive_sha256'] and r['recorded_runtime_sha256']==pending['runtime_sha256'],'CI prerequisite pins differ')
        require(r['model_implementation_modified'] is False and r['diagnostic_gates_modified'] is False and r['full_posteriors_used_for_initialization'] is False,'CI altered statistical execution')
        require(r['all_selected_completed'] is True and r['execution_error'] is None and not r['invalid_fits'] and not r['missing_fit_keys'],'CI execution incomplete or invalid')
        require(r['status'] in ['COMPLETE_ALL_DIAGNOSTICS_PASSED','COMPLETE_WITH_NUMERICAL_GATE_FAILURE'],'CI completion status differs')
        require(r['expected_fit_count']==r['completed_fit_count']==len(expected),'CI completion count differs')
        declared={j['tag']:j for j in r['selected_jobs']};require(set(declared)==set(tags) and len(declared)==len(r['selected_jobs']),'CI declared jobs differ')
        for tag in tags: same_job(declared[tag],jobs[tag],'CI '+model+' '+tag)
        prerequisites={p['fit_key']:p for p in r['prerequisites']};require(set(prerequisites)==set(full_hashes) and len(r['prerequisites'])==5,'CI full-gate references differ')
        for key,p in prerequisites.items():
            require(p['metadata_sha256']==full_hashes[key]['metadata_sha256'] and p['retained_original_posterior_sha256']==full_hashes[key]['posterior_npz_sha256'] and p['posterior_bytes_present_in_ci'] is False,'CI full-gate authenticity differs')
        completed={p['fit_key']:p for p in r['completed_fits']};require(set(completed)==expected and len(r['completed_fits'])==len(expected),'CI completed owner records differ')
        folder=path.parent/'fits'
        require({p.stem for p in folder.glob('*.json')}==expected and {p.stem for p in folder.glob('*.npz')}==expected,'Unexpected or missing CI fit files, including full prerequisite files')
        failed=[]
        for key in sorted(expected):
            require(key not in owners and key not in seen_ci,'Duplicate CI fit ownership')
            item=validate_pair(folder/(key+'.json'),key,jobs[key.split('_',2)[2]],completed[key])
            item.update(owner='frozen_pending_ci',worker=model,chunk=chunk,ci_receipt_sha256=sha(path));owners[key]=item;seen_ci.add(key)
            if not item['diagnostics_passed']: failed.append(key)
        require(sorted(r['diagnostic_failed_fit_keys'])==sorted(failed),'CI failed diagnostic roster differs')
        require((r['status']=='COMPLETE_ALL_DIAGNOSTICS_PASSED')==(not failed),'CI completion status contradicts diagnostic results')
        ci_receipts.append(dict(path=str(path),sha256=sha(path),model=model,chunk=chunk,github_run_id=r.get('github_run_id'),github_sha=r.get('github_sha')))
    require(seen_chunks=={(m,c) for m in ['M1','M2','M3','M4'] for c in (0,1)} and seen_ci==ci_keys and len(owners)==145,'Final owner census incomplete')
    # Validate ALL destination state before publishing any file. Never choose an
    # alternative owner based on diagnostics, performance, or completion order.
    fits=out/'fits';existing={p.stem for p in fits.glob('*.json')}|{p.stem for p in fits.glob('*.npz')}
    require(existing<=set(owners),'Destination contains an unexpected fit')
    preserved=[]
    for key,item in owners.items():
        jp,npz=fits/(key+'.json'),fits/(key+'.npz')
        require(jp.exists()==npz.exists(),key+': partial destination pair; no overwrite attempted')
        if jp.exists():
            require(sha(jp)==item['metadata_sha256'] and sha(npz)==item['posterior_npz_sha256'],key+': destination conflicts with frozen owner')
            preserved.append(key)
    for path in auxiliary:
        target=out/path.name
        require(not target.exists() or sha(target)==sha(path),path.name+': destination prerequisite conflicts')
    out.mkdir(parents=True,exist_ok=True)
    for path in auxiliary: copy_identical_or_new(path,out/path.name)
    readback=[]
    for key,item in sorted(owners.items()):
        copy_identical_or_new(item['posterior_path'],fits/(key+'.npz'))
        copy_identical_or_new(item['metadata_path'],fits/(key+'.json'))
        require(sha(fits/(key+'.json'))==item['metadata_sha256'] and sha(fits/(key+'.npz'))==item['posterior_npz_sha256'],key+': final readback hash differs')
        readback.append({k:(str(v) if isinstance(v,Path) else v) for k,v in item.items()})
    failed=[r['fit_key'] for r in readback if not r['diagnostics_passed']]
    record=dict(status='COMPLETE_FROZEN_OWNER_IMPORT',generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(),complete=True,analysis_ready=not failed,expected_full=5,local_cv_owners=96,ci_cv_owners=44,total_fits=145,diagnostic_failed_fit_keys=failed,preserved_existing_fit_keys=sorted(preserved),overwrites=0,operator_asserted_destination_quiescent=True,pending_manifest_sha256=PENDING_SHA,source_code_sha256=FROZEN_SOURCE_SHA,contract_sha256=FROZEN_CONTRACT_SHA,merger_sha256=sha(Path(__file__)),input_pins=INPUT_PINS,ci_receipts=ci_receipts,owner_readback=readback)
    receipt=out/'final_owner_readback_receipt.json';receipt.write_text(json.dumps(record,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:record[k] for k in ['status','complete','analysis_ready','total_fits','local_cv_owners','ci_cv_owners','diagnostic_failed_fit_keys','overwrites']}))


if __name__=='__main__':main()
