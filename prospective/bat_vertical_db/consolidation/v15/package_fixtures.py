#!/usr/bin/env python3
"""Test v15 archival helpers and source chains without making a scientific release."""
from __future__ import annotations
import argparse
import copy
import hashlib
import importlib.util
import json
from pathlib import Path
import tempfile
import types

HERE = Path(__file__).resolve().parent


def synthetic_execution(package, args, contract, design, pins, offsets):
    """Build labelled temporary evidence, including one failed then repaired fit."""
    expected = package.expected_fits(design)
    jobs = sorted(design['jobs'], key=lambda job: job['tag'])
    args.run_id = 15
    args.execution_commit = '0' * 40
    workers, owner_by_fit, posterior_sources = {}, {}, {}
    passed = dict(passed=True, failure_reasons=[], max_rhat=1.005, predictive_max_rhat=1.006,
                  min_bulk_ess=500., predictive_min_bulk_ess=510., min_tail_ess=450.,
                  predictive_min_tail_ess=460., divergences=0, bfmi_by_chain=[.7, .8, .9, 1.])

    def save(path, value):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(package.json_bytes(value))

    def scenario_pins(scenario):
        return dict(pins, scenario_id=scenario, scenario_effort_ratio=package.SCENARIOS[scenario],
                    scenario_offset_sha256=offsets[scenario], model_source_code_sha256=contract['source_code_sha256'],
                    base_model_source_code_sha256=contract['v13_source_code_sha256'])

    def seed(key, attempt):
        return int.from_bytes(hashlib.sha256(('BatV15|' + key + '|attempt' + str(attempt)).encode()).digest()[:4], 'little') % 2147483647

    for scenario in package.SCENARIOS:
        for key, specification in expected.items():
            model, kind = specification['model'], specification['kind']
            shard = 0 if kind == 'full' else next(i % 4 for i, job in enumerate(jobs) if key.endswith(job['tag']))
            owner = f'{kind}-{scenario}-{model}' + (f'-shard{shard}' if kind == 'cv' else '')
            execution = args.result_dir/scenario/'execution'/owner
            execution.mkdir(parents=True, exist_ok=True)
            (execution/'execution.log').write_text('SYNTHETIC_ARCHIVE_FIXTURE_ONLY\n')
            workers[scenario, owner] = dict(model=model, stage=kind, shard=shard, shards=1 if kind == 'full' else 4)
            metadata_path = args.result_dir/scenario/'fits'/(key + '.json')
            metadata_path.parent.mkdir(parents=True, exist_ok=True)
            posterior = metadata_path.with_suffix('.npz')
            posterior.write_bytes(('SYNTHETIC_ARCHIVE_FIXTURE_ONLY ' + scenario + ' ' + key + '\n').encode())
            repaired = scenario == 'nominal_6_7' and key == 'full_DW_all109'
            attempts = []
            for attempt in range(2 if repaired else 1):
                diagnostics = copy.deepcopy(passed)
                if repaired and attempt == 0:
                    diagnostics.update(passed=False, failure_reasons=['rhat_at_least_1.01'], max_rhat=1.02)
                record = dict(attempt=attempt + 1, config=contract['sampling_schedule'][attempt], seed=seed(key, attempt),
                              elapsed_seconds=0., diagnostics=diagnostics)
                attempts.append(record)
                save(execution/'attempts'/(key + f'_attempt{attempt + 1}.json'), record)
            indices = {'DW': [0, 1, 2, 3], 'DA': [4]}[model]
            metadata = dict(specification, state='completed', fit_key=key,
                            taxon_keys=design['numerical_universe']['taxon_keys'],
                            landscapes=design['numerical_universe']['landscapes'],
                            fresh_warmup=True, all_latent_effects_saved=True, all_24_latent_species=True,
                            shared_landscape_effect=True, heldout_outcomes_physically_replaced_by_zero=True,
                            posterior_reused=False, sampler_seed_policy='same_v15_fit_key_attempt_seeds',
                            posterior_npz=posterior.name, posterior_npz_sha256=package.sha(posterior),
                            active_trait_indices=indices, active_trait_columns=[package.TRAITS[i] for i in indices],
                            diagnostics=copy.deepcopy(passed), attempts=attempts, synthetic_fixture_only=True,
                            **scenario_pins(scenario))
            save(metadata_path, metadata)
            identity = scenario + '|' + key
            owner_by_fit[identity] = owner
            posterior_sources[identity] = dict(owner=owner, metadata_sha256=package.sha(metadata_path),
                                                posterior_sha256=package.sha(posterior), passed=True)
    for artifact_id, ((scenario, owner), worker) in enumerate(workers.items(), 1):
        root = args.result_dir/scenario/'execution'/owner
        model, stage, shard = worker['model'], worker['stage'], worker['shard']
        keys = ([f'full_{model}_all109'] if stage == 'full' else
                [f"cv_{model}_{job['tag']}" for i, job in enumerate(jobs) if i % 4 == shard])
        save(root/'execution_receipt.json', dict(status='COMPLETE_ALL_DIAGNOSTICS_PASSED', stage=stage,
             models=[model], shard=shard, shards=worker['shards'], selected_fit_keys=keys, completed_fit_keys=keys,
             all_diagnostics_passed=True, failed_fit_keys=[], synthetic_fixture_only=True, **scenario_pins(scenario)))
        if stage == 'cv':
            save(root/'full_prerequisite_receipt.json', dict(status='ALL_SIX_FULL_FITS_PASSED_BEFORE_CV',
                 owners=sorted(s+'|'+m for s in package.SCENARIOS for m in package.MODELS),
                 posterior_arrays_loaded=False, posterior_arrays_used_for_initialization=False,
                 synthetic_fixture_only=True, **scenario_pins(scenario)))
        save(root/'artifact_metadata.json', dict(run_id=args.run_id, head_sha=args.execution_commit, artifact={'id': artifact_id}))
        save(root/'retrieval_receipt.json', dict(status='MATERIALIZED_AND_CRC_VERIFIED', run_id=args.run_id,
                                               head_sha=args.execution_commit, artifact_id=artifact_id))
    save(args.result_dir/'merge_receipt.json', dict(status='COMPLETE_ALL216_DIAGNOSTICS_PASSED', expected_fits=216,
         completed_fits=216, full_fits=6, cv_fits=210, failed_fit_keys=[], owner_count=30, fit_reuse=False,
         merger_sha256=package.sha(HERE/'merge_trait_blocks_ci.py'), ci_run_id=args.run_id,
         ci_commit=args.execution_commit, scenario_offset_sha256=offsets, owner_by_fit=owner_by_fit,
         source_posteriors=posterior_sources, completed_attempts=217, diagnostic_repair_fits=1,
         synthetic_fixture_only=True, **pins))
    return package.fit_checks(args, contract, design, pins, offsets)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input-dir', type=Path, required=True)
    ap.add_argument('--v13-design-dir', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    spec = importlib.util.spec_from_file_location('v15_archive_fixture', HERE/'package_release.py')
    package = importlib.util.module_from_spec(spec); spec.loader.exec_module(package)
    args = types.SimpleNamespace(input_dir=a.input_dir, v13_design_dir=a.v13_design_dir, design_dir=HERE,
                                 v12_readback_dir=package.V12/'readback', v13_readback_dir=package.V13/'readback',
                                 v14_readback_dir=package.V14/'readback')
    contract, design, baseline, pins, offsets, references = package.source_checks(args)
    expected = package.expected_fits(design)
    package.require(len(expected) == 72, 'Wrong expected per-scenario partition')
    rejected = {}

    def reject(name, fn):
        try:
            fn()
        except ValueError as error:
            rejected[name] = str(error)
        else:
            raise AssertionError('Invalid archive fixture accepted: '+name)

    with tempfile.TemporaryDirectory(prefix='batv15_package_fixture_') as temp:
        temp = Path(temp); result = temp/'result'; readback = temp/'readback'; readback.mkdir()
        args.result_dir = result; args.readback_dir = readback
        records, owners, attempts, merge = synthetic_execution(package, args, contract, design, pins, offsets)
        package.require(len(records) == 216 and len(owners) == 30 and sum(len(v) for v in attempts.values()) == 217,
                        'Complete synthetic execution gate failed')
        cv_root = result/'nominal_6_7'/'execution'/'cv-nominal_6_7-DW-shard0'

        def mutate_reject(name, path, mutate):
            original = path.read_bytes()
            value = json.loads(original); mutate(value); path.write_bytes(package.json_bytes(value))
            try:
                reject(name, lambda: package.fit_checks(args, contract, design, pins, offsets))
            finally:
                path.write_bytes(original)

        mutate_reject('cv_worker_stage_changed_to_full', cv_root/'execution_receipt.json', lambda x:x.update(stage='full'))
        mutate_reject('cv_full_prerequisite_source_pin_changed', cv_root/'full_prerequisite_receipt.json',
                      lambda x:x.update(source_code_sha256='0'*64))
        mutate_reject('worker_scenario_offset_pin_changed', cv_root/'execution_receipt.json',
                      lambda x:x.update(scenario_offset_sha256='0'*64))
        mutate_reject('worker_selected_fit_duplicated', cv_root/'execution_receipt.json',
                      lambda x:x['selected_fit_keys'].append(x['selected_fit_keys'][0]))
        mutate_reject('worker_fit_order_changed', cv_root/'execution_receipt.json',
                      lambda x:x.update(selected_fit_keys=list(reversed(x['selected_fit_keys'])),
                                        completed_fit_keys=list(reversed(x['completed_fit_keys']))))
        mutate_reject('worker_shard_changed', cv_root/'execution_receipt.json', lambda x:x.update(shard=1))
        mutate_reject('worker_base_model_pin_changed', cv_root/'execution_receipt.json',
                      lambda x:x.update(base_model_source_code_sha256='0'*64))
        mutate_reject('full_prerequisite_scenario_ratio_changed', cv_root/'full_prerequisite_receipt.json',
                      lambda x:x.update(scenario_effort_ratio=1.0))
        mutate_reject('merge_fit_owner_reassigned', result/'merge_receipt.json',
                      lambda x:x['owner_by_fit'].update({'nominal_6_7|full_DW_all109': 'full-nominal_6_7-DA'}))
        attempt_path = next((cv_root/'attempts').glob('*_attempt1.json'))
        mutate_reject('retained_attempt_changed', attempt_path, lambda x:x.update(seed=x['seed']+1))
        original_attempt = attempt_path.read_bytes(); attempt_path.unlink()
        try:
            reject('retained_attempt_missing', lambda: package.fit_checks(args, contract, design, pins, offsets))
        finally:
            attempt_path.write_bytes(original_attempt)
        package.VOLUMES, partition = package.choose_volumes(result, records, owners)
        package.require(partition['chosen_partition'] == 'scenario' and len(package.VOLUMES) == 3,
                        'Small actual source bytes should choose three posterior archives')
        collections, omitted = package.make_collections(args, contract, design, baseline, records, owners, references)
        common = collections['common']
        package.require(all(package.ARCHIVE_ROOT+'/references/'+version+'/readback/'+name in common
                            for version, mapping in references.items() for name in mapping),
                        'Reference manifest union was not fully archived')
        package.require(sum(len(c) for c in collections.values()) == len(set().union(*(set(c) for c in collections.values()))),
                        'Archive partitions overlap')
        payload_root = package.ARCHIVE_ROOT+'/results/'
        payload_counts = {name: sum(path.startswith(payload_root) and '/fits/' in path and path.endswith('.npz') for path in values)
                          for name, values in collections.items() if name != 'common'}
        package.require(set(payload_counts.values()) == {72} and sum(payload_counts.values()) == 216,
                        'Three-archive partition lost a fit')
        sample_volume = next(name for name in collections if name != 'common')
        zipped = package.write_verified_zip(temp/'posterior_fixture.zip', collections[sample_volume])
        common_zip = package.write_verified_zip(temp/'common_fixture.zip', common)
        reject('existing_archive_not_overwritten', lambda: package.write_verified_zip(temp/'posterior_fixture.zip', collections[sample_volume]))
        unsafe_names = ['../escape', '/absolute', 'a\\b', 'line\nbreak', 'nul\0byte', 'C:/drive']
        for index, bad in enumerate(unsafe_names):
            reject('unsafe_member_'+repr(bad), lambda bad=bad: package.safe_member(bad))
            target = temp/f'unsafe_boundary_{index}.zip'
            reject('unsafe_zip_boundary_'+repr(bad), lambda bad=bad, target=target:
                   package.write_verified_zip(target, {bad:dict(data=b'x', bytes=1, sha256=hashlib.sha256(b'x').hexdigest())}))
            package.require(not target.exists(), 'Unsafe ZIP member created an archive before rejection')
        changed = temp/'mutable'; changed.write_bytes(b'original')
        entry = {'x':dict(path=changed, bytes=8, sha256=package.sha(changed))}
        changed.write_bytes(b'changed!')
        reject('changed_stream_source', lambda: package.write_verified_zip(temp/'changed.zip', entry))
        old_ceiling = package.MAX_ARCHIVE_BYTES; package.MAX_ARCHIVE_BYTES = 128
        try:
            reject('archive_exceeds_byte_ceiling', lambda: package.write_verified_zip(temp/'oversize.zip', collections[sample_volume]))
        finally:
            package.MAX_ARCHIVE_BYTES = old_ceiling
        sparse = result/'nominal_6_7'/'large_fixture.bin'
        with sparse.open('wb') as stream:
            stream.seek(600_000_000); stream.write(b'\0')
        package.VOLUMES, split_partition = package.choose_volumes(result, records, owners)
        package.require(split_partition['chosen_partition'] == 'scenario_model' and len(package.VOLUMES) == 6,
                        'Large actual source bytes should choose six posterior archives')
        sparse.unlink()
        split_collections, _ = package.make_collections(args, contract, design, baseline, records, owners, references)
        split_counts = {name:sum(path.startswith(payload_root) and '/fits/' in path and path.endswith('.npz') for path in values)
                        for name,values in split_collections.items() if name != 'common'}
        package.require(set(split_counts.values()) == {36} and sum(split_counts.values()) == 216,
                        'Six-archive partition lost a fit')
        (result/'merge_receipt.json').write_text(json.dumps({'status':'RUNNING'}))
        reject('incomplete_execution_release', lambda: package.fit_checks(args, contract, design, pins, offsets))
        for name in ['summary.json','execution_completeness.json','scoring_receipt.json','numerical_readback.json']:
            (readback/name).write_text(json.dumps({'status':'INCOMPLETE'}))
        reject('incomplete_scientific_readback_release', lambda: package.readback_checks(args, contract, pins, offsets, records))
        wrong = dict(contract['v13_readback_pins']); wrong['row_predictions.csv'] = '0'*64
        reject('altered_historical_reference', lambda: package.reference_manifest(args.v13_readback_dir, wrong, 'v13'))
    report = dict(status='PASS_ARCHIVAL_HELPER_FIXTURES_NO_SCIENTIFIC_RELEASE', model_fitted=False,
                  scientific_release_created=False, synthetic_fixture_only=True,
                  source_and_reference_hashes_checked=True,
                  packager_sha256=package.sha(HERE/'package_release.py'), fixture_sha256=package.sha(__file__),
                  contract_sha256=pins['contract_sha256'], design_manifest_sha256=pins['design_manifest_sha256'],
                  historical_reference_manifest_union_counts={k:len(v) for k,v in references.items()},
                  synthetic_execution_validation=dict(fits=216, workers=30, attempts=217, repaired_fits=1, passed=True),
                  three_posterior_archive_fit_counts=payload_counts, six_posterior_archive_fit_counts=split_counts,
                  common_fixture_member_count=common_zip['archive_members'],
                  common_fixture_crc_and_sha256_readback='passed', posterior_fixture_crc_and_sha256_readback='passed',
                  negative_fixture_count=len(rejected), negative_fixtures_rejected=rejected)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_bytes(package.json_bytes(report))
    print(json.dumps({k:report[k] for k in ['status','negative_fixture_count','common_fixture_member_count']}))


if __name__ == '__main__':
    main()
