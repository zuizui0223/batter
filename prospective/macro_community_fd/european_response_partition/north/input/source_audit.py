"""Check historical screening, source separation and common-model input coverage.

Run python north/input/prepare.py first. Outputs contain aggregated numbers only.
The feature-range check uses unique sampled endpoint cells of known-known pairs,
restricting both regions to the intersection of actually paired species.
"""
import argparse
from hashlib import sha1
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd


def unique_endpoint_features(data, species_ids):
    mask = np.isin(data["sa"], species_ids) & np.isin(data["sb"], species_ids)
    endpoints = np.unique(np.concatenate([data["ca"][mask], data["cb"][mask]]))
    return data["raw"][endpoints]


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, default=here)
    parser.add_argument('--out', type=Path, default=here)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    root = args.inputs.resolve()
    os.chdir(root)

    source = Path('src/fixed_northern_transfer_v1.py').read_bytes()
    pin = json.loads((here / 'input_manifest.json').read_text())['source_files']
    git_hash = next(item['git_blob_sha1'] for item in pin if
                    item['path'].endswith('/fixed_northern_transfer_v1.py'))
    if sha1(b'blob ' + str(len(source)).encode() + b'\0' + source).hexdigest() != git_hash:
        raise ValueError('Historical replay source hash mismatch')
    prefix, separator, _ = source.decode().partition('def weights(d,sel):')
    if not separator:
        raise ValueError('Missing end of historical pair reconstruction')
    hist = {}
    exec(compile(prefix, 'src/fixed_northern_transfer_v1.py', 'exec'), hist)

    north = hist['test']
    previous = hist['old']
    spatial = ['bx', 'by']
    old_blocks = set(previous[spatial].itertuples(index=False, name=None))
    new_blocks = set(north[spatial].itertuples(index=False, name=None))
    provider_overlap = len(set(previous.dataset_key) & set(north.dataset_key))
    block_overlap = len(old_blocks & new_blocks)
    A, B = hist['A'], hist['B']
    common = np.intersect1d(np.union1d(A['sa'], A['sb']), np.union1d(B['sa'], B['sb']))
    src = unique_endpoint_features(A, common)
    tgt = unique_endpoint_features(B, common)
    if len(common) != 10 or provider_overlap or block_overlap:
        raise ValueError('Historical support or split changed')

    bounds = np.quantile(src, [0, .05, .50, .95, 1], axis=0)
    within = (tgt >= bounds[0]) & (tgt <= bounds[-1])
    central = (tgt >= bounds[1]) & (tgt <= bounds[-2])
    rows = []
    for i, name in enumerate(hist['features']):
        rows.append(dict(feature=name, reference_min=bounds[0,i],
                         reference_q05=bounds[1,i], reference_q50=bounds[2,i],
                         reference_q95=bounds[3,i], reference_max=bounds[4,i],
                         north_min=tgt[:,i].min(), north_q50=np.median(tgt[:,i]),
                         north_max=tgt[:,i].max(),
                         north_n_outside_minmax=int((~within[:,i]).sum()),
                         north_n_outside_central90=int((~central[:,i]).sum())))
    pd.DataFrame(rows).to_csv(out / 'feature_support.csv', index=False)

    taxa = ['Plecotus auritus', 'Rhinolophus ferrumequinum', 'Myotis daubentonii',
            'Myotis nattereri', 'Nyctalus leisleri']
    rows = []
    for name in taxa:
        frame = north[north.species.eq(name)]
        pre = hist['q'].loc[hist['north'] & hist['q'].species.eq(name)]
        disjoint = hist['q'].loc[hist['north'] & hist['unseen'] & hist['q'].species.eq(name)]
        rows.append(dict(species=name, north_all_records_before_design=int(pre.records.sum()),
                         disjoint_source_and_block_records_before_forest_screen=int(disjoint.records.sum()),
                         positive_rows=len(frame), cells=len(
            frame[['cell_x','cell_y']].drop_duplicates()), raw_records=int(frame.records.sum()),
            retained_records=int(frame.screened_records.sum()),
            explicit_roost_records=int(frame.flag_roost_context.sum()),
            acoustic_context_records=int(frame.flag_acoustic_context.sum()),
            capture_context_records=int(frame.flag_capture_context.sum()),
            protocol_present_records=int(frame.protocol_present.sum()),
            event_present_records=int(frame.event_present.sum())))
    pd.DataFrame(rows).to_csv(out / 'focal_observation_metadata.csv', index=False)

    acquisition = json.loads(Path('src/FIXED_SNAPSHOT_ACQUISITION_RECEIPT_V1.json').read_text())
    report = {
        'snapshot_date': acquisition['snapshot_date'], 'snapshot_doi': acquisition['doi'],
        'record_filters': acquisition['filters'],
        'forest_rule': 'Tree cover >=30%, RH98 >5m plus common environmental support and >=95% joint native profile coverage',
        'geography': 'Entire 1km cell beyond northern edge of GVSM training latitudes, >51.6 degrees N',
        'old_all_recorded_cell_provider_intersection': provider_overlap,
        'old_all_recorded_cell_200km_block_intersection': block_overlap,
        'historical_pair_replay': hist['report']['pair_data'],
        'north_all_taxa_eligible_cells': B['cells'],
        'north_all_taxa_actual_sampled_endpoint_cells': int(len(np.union1d(B['ca'], B['cb']))),
        'old_all_taxa_eligible_cells': A['cells'],
        'old_all_taxa_actual_sampled_endpoint_cells': int(len(np.union1d(A['ca'], A['cb']))),
        'common_species': int(len(common)), 'common_network_old_unique_endpoint_cells': len(src),
        'common_network_north_unique_endpoint_cells': len(tgt),
        'north_outside_old_minmax_at_least_one_feature': int((~within.all(axis=1)).sum()),
        'north_outside_old_minmax_at_least_one_baseline_feature': int((~within[:,:-1].all(axis=1)).sum()),
        'north_outside_old_minmax_for_R50': int((~within[:,-1]).sum()),
        'limits': [
            'Feature support uses all ten common taxa, no weights and one count per unique compared endpoint cell. Per-feature ranges are marginal.',
            'Observation flag counts describe original records in positive retained species-cell-provider-year-license rows before roost subtraction. Flags may overlap, and missing protocol or event metadata does not determine observation method.',
            'GVSM R50 is a mapped profile ratio extrapolated here. Terrain, forest type and measured GEDI PAVD are unavailable in the common northern comparison.',
        ],
    }
    (out / 'source_audit.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({k:v for k,v in report.items() if 'minmax' in k or 'common_network' in k}))


if __name__ == '__main__':
    main()
