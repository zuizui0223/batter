#!/usr/bin/env python3
"""Package the completed v10 readback without refitting, uploading, or git changes."""
from __future__ import annotations
import argparse, collections, datetime as dt, hashlib, json, re, shutil, tempfile, zipfile
from pathlib import Path

SOURCE_COMMIT='1b42f45b1b9b3abb39adfa1f899a22f2350eeff8'
CI_COMMIT='b2de8415a2fcc8e06e92e111ae6f545bafb5a073'
CI_RUN=49188692889
SOURCE_SHA='8433726bee1ed4d4df641480243e8a381751636626c76c0d0815bba5e4b58b71'
CONTRACT_SHA='ff412d9916c6a6bedcef3d251e8ecebf97c375bbbcdb8764d548d6c5a3dd3567'
DATE='20261214'
ZIP_NAME=f'BatVerticalDB_v10_models_cv_{DATE}.zip'
REPORT_NAME=f'BatVerticalDB_v10_results_ja_{DATE}.md'
FIGURE_NAME=f'BatVerticalDB_v10_forest_cv_{DATE}.png'


def require(x,message):
    if not x:raise ValueError(message)

def load(path):return json.loads(Path(path).read_text())

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()

def excluded(path):
    return ('__pycache__' in path.parts or path.suffix in {'.pyc','.tmp'} or
        path.name.startswith('prior_predictive_superseded_') or
        path.name=='full_fit_review.md' or 'template' in path.name.lower() or
        path.name in {'release_manifest.json','SHA256SUMS.txt'})


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ['result-dir','input-dir','code-dir','worker-root','ci-artifact-root','deliverable-dir']:
        ap.add_argument('--'+name,type=Path,required=True)
    ap.add_argument('--final-readback-commit',required=True)
    args=ap.parse_args()
    require(re.fullmatch('[0-9a-f]{40}',args.final_readback_commit),'A full40-character final readback commit is required')
    result,inp,code,workers,ci,deliver=[getattr(args,n).resolve() for n in ['result_dir','input_dir','code_dir','worker_root','ci_artifact_root','deliverable_dir']]
    require(sha(code/'run_models.py')==SOURCE_SHA and sha(code/'CONTRACT.json')==CONTRACT_SHA,'Frozen model or contract changed')
    execution=load(result/'execution_receipt.json');owner=load(result/'final_owner_readback_receipt.json');summary=load(result/'summary.json')
    counts=execution['counts']
    require(execution['complete'] is True and counts['expected']==counts['completed']==145 and counts['missing']==counts['invalid']==0,'All145 integrity-verified fits must be complete before packaging')
    require(owner['complete'] is True and owner['total_fits']==145 and owner['local_cv_owners']==96 and owner['ci_cv_owners']==44,'Final frozen-owner readback is incomplete')
    jobs=load(result/'job_manifest.json')['jobs'];require(len(jobs)==28,'Expected28 canonical CV training sets')
    expected={f'full_M{m}_all99' for m in range(5)}|{f'cv_M{m}_{j["tag"]}' for m in range(5) for j in jobs}
    require(len(expected)==145,'Duplicate canonical fit keys')
    require({p.stem for p in (result/'fits').glob('*.json')}==expected and {p.stem for p in (result/'fits').glob('*.npz')}==expected,'Exactly145 metadata/posterior pairs are required')
    owner_by_key={r['fit_key']:r for r in owner['owner_readback']};require(set(owner_by_key)==expected,'Owner readback roster differs')
    observed_failures=[]
    for key in sorted(expected):
        jp,npz=result/'fits'/(key+'.json'),result/'fits'/(key+'.npz');m=load(jp)
        require(m['source_code_sha256']==SOURCE_SHA and m['contract_sha256']==CONTRACT_SHA and m['state']=='completed',key+': model provenance differs')
        hashes={'metadata_sha256':sha(jp),'posterior_npz_sha256':sha(npz)}
        for field,digest in hashes.items():
            require(execution['verified_fit_file_hashes'][key][field]==owner_by_key[key][field]==digest,key+': final fit hash differs')
        require(m['posterior_npz_sha256']==hashes['posterior_npz_sha256'],key+': posterior reference differs')
        if not m['diagnostics']['passed']:observed_failures.append(key)
    require(len(observed_failures)==counts['failed'] and sorted(observed_failures)==sorted(owner['diagnostic_failed_fit_keys']),'Final diagnostic counts differ')
    report=result/'README_ja.md';primary_figure=result/'figures'/'bat_vertical_v10_cv_leave_landscape.png'
    required=['independent_readback.json','mcse_diagnostic.json','mcse_forest_scores.csv','mcse_paired_increments.csv']
    # The reference README can have either standard Markdown or text naming.
    for name in required:require((result/name).is_file(),'Missing requested readback: '+name)
    reference=result/'verification_reference'/'completed_landscape_mode'
    require(reference.is_dir() and any(p.name.lower().startswith('readme') for p in reference.iterdir()),'Exact forest-only verification reference and README are required')
    require(report.is_file() and primary_figure.is_file(),'Final Japanese report and primary forest figure are required')
    count_text=f'予定{counts["expected"]}fit中、完了{counts["completed"]}、最終診断合格{counts["passed"]}、最終診断不合格{counts["failed"]}、未到着{counts["missing"]}、整合性違反{counts["invalid"]}'
    require(count_text in report.read_text(),'Japanese report does not contain the current final execution counts')
    files={};exclusions=[]
    def add(path,arcname):
        require(path.is_file() and not path.is_symlink(),'Only real regular package files are accepted: '+str(path))
        require(arcname not in files,'Duplicate archive path: '+arcname);files[arcname]=path
    for path in sorted(result.rglob('*')):
        if not path.is_file():continue
        relative=path.relative_to(result)
        if excluded(relative):exclusions.append(str(relative));continue
        add(path,relative.as_posix())
    for path in sorted(inp.rglob('*')):
        if path.is_file() and '__pycache__' not in path.parts:add(path,'inputs/'+path.relative_to(inp).as_posix())
    for path in sorted(code.iterdir()):
        if path.is_file() and path.suffix in {'.py','.json','.md','.txt'} and not excluded(path):add(path,'code/'+path.name)
    workflow=workers/'bat-vertical-models-v10-pending.yml'
    require(workflow.is_file(),'Historical CI workflow is required')
    add(workflow,'code/'+workflow.name)
    # Original full-fit JSONs in code/ci_prerequisites and local/CI fit folders
    # are deliberately not copied again. The authoritative145 pairs are in fits/.
    for m in range(5):
        folder=workers/f'v10_model_{m}';receipt=folder/'execution_model_receipt.json'
        require(receipt.is_file(),f'Missing M{m} local worker receipt')
        for path in sorted(folder.iterdir()):
            if path.is_file() and 'receipt' in path.name:add(path,f'execution/local/M{m}/'+path.name)
        for path in sorted((folder/'bounded_execution').rglob('*')):
            if path.is_file() and path.suffix!='.lock':add(path,f'execution/local/M{m}/bounded_execution/'+path.relative_to(folder/'bounded_execution').as_posix())
    for path in sorted(workers.glob('v10_model_*.log')):add(path,'execution/local_logs/'+path.name)
    ci_paths=sorted(ci.rglob('ci_execution_receipt.json'));require(len(ci_paths)==8,'Exactly8 CI execution receipts required')
    ci_provenance=[];seen=set()
    for receipt_path in ci_paths:
        r=load(receipt_path);identity=(r['model'],r['chunk']);require(identity not in seen,'Duplicate CI receipt');seen.add(identity)
        require(r['all_selected_completed'] is True and str(r['github_run_id'])==str(CI_RUN) and r['github_sha']==CI_COMMIT,'CI run provenance or completion differs')
        prefix=f'execution/ci/{r["model"]}_chunk{r["chunk"]}/'
        for path in sorted(receipt_path.parent.iterdir()):
            if path.is_file() and path.suffix!='.zip':add(path,prefix+'payload/'+path.name)
        artifact_root=receipt_path.parent.parent
        for name in ['artifact_metadata.json','retrieval_receipt.json']:
            path=artifact_root/name;require(path.is_file(),'Missing CI retrieval provenance: '+str(path));add(path,prefix+name)
        retrieval=load(artifact_root/'retrieval_receipt.json')
        require(retrieval['expected_digest_matched'] is True and retrieval['zip_crc']=='passed','Upstream CI archive verification failed')
        ci_provenance.append(dict(model=r['model'],chunk=r['chunk'],artifact_id=retrieval['artifact_id'],artifact_name=retrieval['artifact_name'],archive_sha256=retrieval['archive_sha256'],execution_receipt_sha256=sha(receipt_path)))
    require(seen=={(m,c) for m in ['M1','M2','M3','M4'] for c in (0,1)},'Expected8 model-by-chunk identities')
    for path in sorted(ci.glob('*.json')):add(path,'execution/ci/'+path.name)
    archive_fit_json=[x for x in files if x.startswith('fits/') and x.endswith('.json')]
    archive_fit_npz=[x for x in files if x.startswith('fits/') and x.endswith('.npz')]
    require(len(archive_fit_json)==len(archive_fit_npz)==145,'Authoritative fit files must occur exactly once')
    require(not any('/fits/' in x and not x.startswith('fits/') for x in files),'Duplicate fit directories entered the package')
    deliver.mkdir(parents=True,exist_ok=True)
    output_names=[ZIP_NAME,REPORT_NAME,FIGURE_NAME,f'BatVerticalDB_v10_release_manifest_{DATE}.json',f'BatVerticalDB_v10_package_receipt_{DATE}.json',ZIP_NAME+'.sha256']
    require(not any((deliver/name).exists() for name in output_names),'A named release output already exists; use a clean deliverable directory for an explicit new package')
    with tempfile.TemporaryDirectory(prefix='batv10_package_',dir=deliver) as tmp:
        temp=Path(tmp)
        reproduction=temp/'REPRODUCE.md'
        reproduction.write_text('# Reproduce the frozen v10 analysis\n\nThe Japanese results report is README_ja.md at this archive root. The current three-mode tables are also at the root; verification_reference/completed_landscape_mode preserves the exact earlier forest-only tables referenced by independent checks.\n\n## Fresh local execution\n\nUse Python3.12 and install code/requirements.txt in a separate environment. From this archive root run:\n\n```bash\npython -m pip install -r code/requirements.txt\npython code/run_models.py --input-dir inputs --result-dir rerun --stage all\npython code/summarize.py --input-dir inputs --result-dir rerun\npython code/plot_results.py --result-dir rerun\npython code/diagnostic_mcse.py --input-dir inputs --result-dir rerun\n```\n\nThe archive retains the original posterior bytes, diagnostics and all retry records; a fresh run is a reproduction, not a replacement chosen by its results. Source paths in execution receipts describe the original workspace.\n\nThe historical CI-only wrapper used five authentic full-fit metadata files as its completed-fit gate; it did not initialize CV from their posteriors. To inspect that continuation, the full metadata files are already available once under fits/, and the prior/runtime receipts are at the root. They can be copied to a temporary code/ci_prerequisites directory if needed; no duplicate full posterior or placeholder is included.\n\nSHA256SUMS.txt covers every other archive member, including release_manifest.json. The external package receipt records the ZIP digest and CRC/member-hash readback.\n')
        add(reproduction,'REPRODUCE.md')
        payload_hashes={name:sha(path) for name,path in sorted(files.items())}
        manifest=dict(release='BatVerticalDB v10 models and grouped CV',user_facing_date='2026-12-14 Asia/Tokyo',created_utc=dt.datetime.now(dt.timezone.utc).isoformat(),repository='zuizui0223/batter',source_commits={'model_freeze':SOURCE_COMMIT,'execution_orchestration':'7478258cc364a5c44f77208ff0e90b3014704080','pending_ci':CI_COMMIT,'final_readback':args.final_readback_commit},actions={'design_run':49179304310,'design_artifact':16703611786,'pending_cv_run':CI_RUN},execution_counts=counts,complete=execution['complete'],analysis_ready=execution['analysis_ready'],diagnostic_failed_fit_keys=observed_failures,comparison_availability={mode:rec['complete'] for mode,rec in summary['retrospective_cv'].items()},source_code_sha256=SOURCE_SHA,contract_sha256=CONTRACT_SHA,source_file_hashes={n:h for n,h in payload_hashes.items() if n.startswith('code/')},input_file_hashes={n:h for n,h in payload_hashes.items() if n.startswith('inputs/')},core_result_hashes={n:h for n,h in payload_hashes.items() if '/' not in n},ci_artifacts=ci_provenance,authoritative_fit_metadata_count=145,authoritative_posterior_count=145,archive_member_count=len(files)+2,sha256_file_manifest='SHA256SUMS.txt',hash_manifest_exclusion='SHA256SUMS.txt excludes its own hash; all other archive members are covered.',readme='README_ja.md',current_results='Archive-root tables contain all final modes. verification_reference contains the exact earlier forest-only state for hash-bound independent readbacks.',excluded_stale_result_files=exclusions,duplicate_fit_copies_excluded=['code/ci_prerequisites/full_*.json','worker result fits/','CI artifact fits/ and original CI ZIP containers'])
        manifest_path=temp/'release_manifest.json';manifest_path.write_text(json.dumps(manifest,indent=2,allow_nan=False)+'\n');add(manifest_path,'release_manifest.json')
        hashes={name:sha(path) for name,path in sorted(files.items())}
        checksum_path=temp/'SHA256SUMS.txt';checksum_path.write_text(''.join(f'{digest}  {name}\n' for name,digest in hashes.items()));add(checksum_path,'SHA256SUMS.txt')
        zip_path=temp/ZIP_NAME
        with zipfile.ZipFile(zip_path,'w',allowZip64=True,compression=zipfile.ZIP_DEFLATED,compresslevel=6) as archive:
            for name,path in sorted(files.items()):archive.write(path,arcname=name,compress_type=zipfile.ZIP_STORED if path.suffix=='.npz' else zipfile.ZIP_DEFLATED)
        with zipfile.ZipFile(zip_path) as archive:
            require(len(archive.namelist())==len(set(archive.namelist()))==len(files) and set(archive.namelist())==set(files),'ZIP member census differs')
            require(archive.testzip() is None,'ZIP CRC readback failed')
            for name,digest in hashes.items():
                with archive.open(name) as member:
                    h=hashlib.sha256()
                    for block in iter(lambda:member.read(1024*1024),b''):h.update(block)
                require(h.hexdigest()==digest,'ZIP member SHA256 readback differs: '+name)
            require(archive.read('SHA256SUMS.txt')==checksum_path.read_bytes(),'ZIP SHA256 manifest differs')
        zip_sha=sha(zip_path)
        receipt=dict(zip_name=ZIP_NAME,zip_sha256=zip_sha,zip_bytes=zip_path.stat().st_size,archive_members=len(files),fit_metadata_count=145,posterior_count=145,zip_crc_readback='passed',all_member_sha256_readback='passed',release_manifest_sha256=sha(manifest_path),sha256sums_sha256=sha(checksum_path),final_readback_commit=args.final_readback_commit,packager_sha256=sha(Path(__file__)),standalone_files={REPORT_NAME:sha(report),FIGURE_NAME:sha(primary_figure)})
        shutil.copy2(report,deliver/REPORT_NAME);shutil.copy2(primary_figure,deliver/FIGURE_NAME)
        shutil.copy2(manifest_path,deliver/f'BatVerticalDB_v10_release_manifest_{DATE}.json')
        zip_path.replace(deliver/ZIP_NAME)
        (deliver/(ZIP_NAME+'.sha256')).write_text(zip_sha+'  '+ZIP_NAME+'\n')
        (deliver/f'BatVerticalDB_v10_package_receipt_{DATE}.json').write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n')
    print(json.dumps(receipt,indent=2,allow_nan=False))


if __name__=='__main__':main()
