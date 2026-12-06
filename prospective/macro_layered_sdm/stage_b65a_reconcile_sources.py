#!/usr/bin/env python3
"""Replay the B65A source-only bibliography audit; never calculate effects.

Run from the repository root. Requires pandas and openpyxl already used by the
project. All source files are pinned. No network calls; no R code execution.
Similarity is a bibliography-review aid, not an ecological statistic.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import re
import unicodedata
import zipfile
from collections import Counter
from pathlib import Path

import pandas as pd


PINS = {
    "prospective/macro_layered_sdm/sources/b65a/fricke_network_references.csv":
        "f760ba9d7d9f5111e9e4e77f2b8ce1d0b04b6ee329d3e0b9107d869a2ed1882d",
    "prospective/macro_layered_sdm/sources/b65a/source_receipt.json":
        "005b9410219c865b0c33dbda431b6f644c6ff422e1009f05f2fe759836ed024f",
    "recovered/neobat.zip":
        "9f79221e5b1b06bafe8c61be28f669d680f05d931fdb8258a6fdd7f84f991bf1",
    "recovered/b59b.zip":
        "dd9fc2cdfc14991409e7feced1b74a3aa267da30cbc3c267c1532cc04a86be90",
    "prospective/macro_layered_sdm/B64C_NETWORK_CENSUS.csv":
        "4e3b9d87494b48a63f9289bd371ece02ea770767835b741ee667b11ecf3aef12",
    "prospective/macro_layered_sdm/B64C_EXTERNAL_BAT_FOOD_LINKS.csv":
        "866e7905456e1b4cd0a745408938bb9a384738ccd54163c6cb600df1aa854048",
}
MEMBER_PINS = {
    "NeoBat_Interactions_References.csv":
        "44320209caf48c237981b5de30ecd5de6262211ecbbdf0a5336b275f80879c18",
    "NeoBat_Interactions_Sites.csv":
        "44fc3fc26a1aea37107cd2af3c97031e558890ba4366740c40ab7575e10ebfe2",
    "original_workbook.xlsx":
        "01735a9ee03563dc536583f8e202c2c2a7e8b64f8236d17deffb01a1a3ae833f",
}


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def pinned_read(root: Path, name: str, manifest: list) -> bytes:
    data = (root / name).read_bytes()
    expected = PINS[name]
    if sha(data) != expected:
        raise ValueError(f"Source pin mismatch: {name}")
    manifest.append(dict(path=name, size=len(data), sha256=expected))
    return data


def member(archive: bytes, suffix: str, manifest: list) -> bytes:
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        choices = [x for x in z.namelist() if x == suffix or x.endswith('/' + suffix)]
        if len(choices) != 1:
            raise ValueError(f"Need unique archive member {suffix}, got {choices}")
        data = z.read(choices[0])
    actual = sha(data)
    if suffix in MEMBER_PINS and actual != MEMBER_PINS[suffix]:
        raise ValueError(f"Member pin mismatch: {suffix}")
    manifest.append(dict(member=choices[0], size=len(data), sha256=actual))
    return data


def csv_bytes(data: bytes, encoding: str = 'utf-8') -> pd.DataFrame:
    return pd.read_csv(io.BytesIO(data), encoding=encoding, dtype=str, keep_default_na=False)


def normalize(text: str) -> str:
    text = unicodedata.normalize('NFKD', str(text)).encode('ascii', 'ignore').decode().lower()
    return ' '.join(re.sub(r'[^a-z0-9]+', ' ', text).split())


def year(text: str) -> str:
    match = re.search(r'\b(?:19|20)\d\d[a-z]?', str(text).lower())
    return match.group(0) if match else ''


def first_author(text: str) -> str:
    # Spaces/hyphens are immaterial to candidate surname matching. This remains
    # a candidate rule, not automatic publication identity adjudication.
    return normalize(text.split(',')[0].split(' et al')[0].split(' and ')[0]).replace(' ', '')


def words(text: str) -> set[str]:
    return {x for x in normalize(text).split() if len(x) > 3}


def joined(values) -> str:
    return ' | '.join(sorted(set(str(x) for x in values if str(x))))


def dump_csv(frame: pd.DataFrame, out: Path, name: str) -> None:
    frame.to_csv(out / name, index=False, lineterminator='\n')


def source_type(citation: str, study: str) -> str:
    if 'Thesis.' in citation:
        return 'THESIS'
    if study == 'Lou 2007':
        return 'PROJECT_REPORT'
    if study == 'Engel 2000':
        return 'MONOGRAPH'
    if study in {'Lima 2016', 'Shilton 2009'}:
        return 'BOOK_CHAPTER'
    return 'JOURNAL_ARTICLE'


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path('.'))
    parser.add_argument('--out', type=Path, default=Path('b65a_provenance/output'))
    parser.add_argument('--decisions', type=Path,
                        default=Path(__file__).with_name('review_decisions.json'),
                        help='Explicit versioned review JSON (no automatic source admission).')
    args = parser.parse_args()
    root, out = args.root.resolve(), args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    manifest: list[dict] = []
    raw = {name: pinned_read(root, name, manifest) for name in PINS}
    original = raw['prospective/macro_layered_sdm/sources/b65a/fricke_network_references.csv']
    receipt = json.loads(raw['prospective/macro_layered_sdm/sources/b65a/source_receipt.json'])
    assert receipt['inner']['sha256'] == '9104befc86f96058e88b74f0a204d8a6055197c95b97079a87dc29beea400033'
    assert receipt['inner']['bytes'] == 13162238
    assert receipt['inner']['crc_passed'] and receipt['inner']['catalogue_hash_matched']
    receipt_ref = [r for r in receipt['preserved_members']
                   if r['path'] == 'fricke_network_references.csv']
    assert len(receipt_ref) == 1
    assert receipt_ref[0]['sha256'] == sha(original)
    assert receipt_ref[0]['bytes'] == len(original)
    decoded = original.decode('mac_roman', errors='strict')
    assert decoded.encode('mac_roman', errors='strict') == original
    decoding = {}
    for encoding in ['utf-8', 'cp1252', 'mac_roman']:
        try:
            original.decode(encoding, errors='strict')
            decoding[encoding] = 'STRICT_DECODE_SUCCEEDED'
        except UnicodeDecodeError as exc:
            decoding[encoding] = f'STRICT_DECODE_FAILED_BYTE_{exc.start}'
    bibliography = pd.read_csv(io.StringIO(decoded), dtype=str, keep_default_na=False)
    assert bibliography.columns.tolist() == ['Study ID', 'Reference']
    assert len(bibliography) == 247 and bibliography['Study ID'].is_unique
    bibliography.insert(0, 'original_csv_data_row', range(1, len(bibliography) + 1))

    census = csv_bytes(raw['prospective/macro_layered_sdm/B64C_NETWORK_CENSUS.csv'])
    links = csv_bytes(raw['prospective/macro_layered_sdm/B64C_EXTERNAL_BAT_FOOD_LINKS.csv'])
    assert 'source_excel_row' in links.columns
    assert len(census) == 100 and census['net.id'].nunique() == 100
    assert census['study.id'].nunique() == 62
    assert len(links) == 1917 and links['animal.accepted.species'].nunique() == 92
    assert len(links[['latitude', 'longitude']].drop_duplicates()) == 74
    assert set(census['study.id']) == set(links['study.id'])
    assert int(census['rows'].astype(int).sum()) == len(links)
    assert set(census['study.id']) <= set(bibliography['Study ID'])

    neozip = raw['recovered/neobat.zip']
    neo = csv_bytes(member(neozip, 'NeoBat_Interactions_References.csv', manifest), 'latin1')
    sites = csv_bytes(member(neozip, 'NeoBat_Interactions_Sites.csv', manifest), 'latin1')
    assert len(neo) == 169 and neo['RefCode'].is_unique
    azzip = raw['recovered/b59b.zip']
    azrows = csv_bytes(member(azzip, 'all_reference_region_rows.csv', manifest))
    workbook = member(azzip, 'original_workbook.xlsx', manifest)
    azbib = pd.read_excel(io.BytesIO(workbook), sheet_name='Bibliography',
                         header=None, dtype=str, keep_default_na=False)
    assert azbib.shape == (312, 1)
    azbib.columns = ['Reference']
    azbib.insert(0, 'bibliography_row', range(1, len(azbib) + 1))
    assert azrows['reference'].nunique() == 311

    decisions_path = args.decisions.resolve()
    decision_bytes = decisions_path.read_bytes()
    decisions = json.loads(decision_bytes)
    decision_label = str(decisions_path.relative_to(root)) if decisions_path.is_relative_to(root) else str(decisions_path)
    manifest.append(dict(path=decision_label, size=len(decision_bytes),
                         sha256=sha(decision_bytes), role='REVIEW_DECISION_INPUT'))
    evidence = pd.DataFrame(decisions['external_evidence'])
    dump_csv(evidence, out, 'external_evidence.csv')

    # Candidate mapping for all 311 database labels. Ambiguity and year conflicts
    # are retained; only explicit focal adjudications assert an exact identity.
    azlabels = []
    for label, g in azrows.groupby('reference', sort=True):
        author_candidates = azbib[azbib.Reference.map(first_author) == first_author(label)]
        exact = author_candidates[author_candidates.Reference.map(year) == year(label)]
        if len(exact) == 1:
            status = 'ONE_AUTHOR_YEAR_CANDIDATE_NOT_AUTOMATIC_ADMISSION'
            choices = exact
        elif len(exact) > 1:
            status = 'MULTIPLE_AUTHOR_YEAR_CANDIDATES'
            choices = exact
        elif len(author_candidates):
            status = 'AUTHOR_ONLY_YEAR_CONFLICT_CANDIDATE'
            choices = author_candidates
        else:
            status = 'NO_BIBLIOGRAPHY_LINE_CANDIDATE'
            choices = author_candidates
        azlabels.append(dict(reference=label, raw_reference_forms=joined(g.Reference),
                             country_regions=joined(g.country_region), database_rows=len(g),
                             bibliography_candidate_rows=joined(choices.bibliography_row),
                             citation_lookup_status=status))
    azlabels = pd.DataFrame(azlabels)
    dump_csv(azlabels, out, 'aziz_311_reference_labels.csv')
    dump_csv(azbib, out, 'aziz_312_bibliography_lines.csv')
    dump_csv(neo, out, 'neobat_169_references.csv')
    dump_csv(sites, out, 'neobat_site_sampling_metadata.csv')
    dump_csv(bibliography, out, 'original_bibliography_macroman_utf8.csv')

    lookup = bibliography.set_index('Study ID')['Reference'].to_dict()
    cited_key = {k: hashlib.sha256(normalize(v).encode()).hexdigest()[:16]
                 for k, v in lookup.items()}
    pub_matches = {x['study_id']: x for x in decisions['publication_matches']}
    assert len(pub_matches) == 18
    neo_lookup = neo.set_index('RefCode')['Reference'].to_dict()
    az_lookup = azbib.set_index('bibliography_row')['Reference'].to_dict()
    az_label_set = set(azrows.reference)
    pair_rows = []
    for kind, entries in [('PUBLICATION_MATCH', decisions['publication_matches']),
                          ('CAMPAIGN_REVIEW', decisions['campaign_reviews'])]:
        for entry in entries:
            r = dict(entry)
            assert r['study_id'] in set(census['study.id'])
            r['review_kind'] = kind
            r['source_citation'] = lookup[r['study_id']]
            r['evidence_ids'] = ' | '.join(r.get('evidence_ids', []))
            r['status'] = r.get('status', 'CONFIRMED_SAME_PUBLICATION')
            if r['old_source'] == 'NeoBat':
                assert r['old_id'] in neo_lookup
                r['old_citation'] = neo_lookup[r['old_id']]
                sg = sites[sites.RefCode == r['old_id']]
                r['old_sites'] = joined(sg.Locality)
                r['old_sampling_years'] = joined(sg.YearStart + '-' + sg.YearEnd)
                r['old_methods'] = joined(sg.SamplingMethod)
            else:
                assert r['old_id'] in az_label_set
                r['old_citation'] = az_lookup[r['bib_row']]
                ag = azrows[azrows.reference == r['old_id']]
                r['old_sites'] = joined(ag.country_region)
                r['old_sampling_years'] = ''
                r['old_methods'] = ''
            pair_rows.append(r)
    pair_frame = pd.DataFrame(pair_rows).fillna('')
    dump_csv(pair_frame, out, 'reviewed_publication_and_campaign_pairs.csv')

    # Exhaustive bibliographic comparison preserves every source pair. The
    # candidate-score table makes omissions reviewable; scores never admit data.
    old = [('NeoBat', str(r.RefCode), str(r.Reference)) for r in neo.itertuples()]
    old += [('Aziz_bibliography', str(r.bibliography_row), str(r.Reference))
            for r in azbib.itertuples()]
    old_features = [(a, b, c, words(c), first_author(c), year(c)) for a, b, c in old]
    scores = []
    for study in sorted(set(census['study.id'])):
        citation = lookup[study]
        sw = words(citation)
        for source, oid, _, ow, oa, oy in old_features:
            scores.append(dict(study_id=study, old_source=source, old_id=oid,
                               citation_word_jaccard=len(sw & ow) / max(1, len(sw | ow)),
                               same_first_author=first_author(citation) == oa,
                               same_citation_year=year(citation) == oy))
    scores_frame = pd.DataFrame(scores)
    assert len(scores_frame) == 62 * (169 + 312)
    dump_csv(scores_frame, out, 'all_bibliography_pair_diagnostics.csv')
    top = scores_frame.sort_values('citation_word_jaccard', ascending=False).groupby(
        ['study_id', 'old_source'], sort=True).head(3)
    candidates = pd.concat([top, scores_frame[scores_frame.same_first_author]]).drop_duplicates()
    candidates = candidates.sort_values(['study_id', 'old_source', 'citation_word_jaccard'],
                                        ascending=[True, True, False])
    dump_csv(candidates, out, 'bibliographic_review_candidates.csv')

    campaign_ids = {x['study_id'] for x in decisions['campaign_reviews']}
    collision_ids = set()
    for r in decisions['internal_reviews']:
        if r['status'].startswith('CITATION_COLLISION'):
            collision_ids.update([r['study_id'], r['other_study_id']])
    internal_ids = {k for x in decisions['internal_reviews']
                    for k in [x['study_id'], x['other_study_id']]}
    notes_by_id = {x['study_id']: x for x in decisions['source_notes']}
    study_rows = []
    for study, g in census.groupby('study.id', sort=True):
        citation = lookup[study]
        lg = links[links['study.id'] == study]
        if study in pub_matches:
            status = 'EXCLUDE_CONFIRMED_PUBLICATION_OVERLAP'
        elif study in collision_ids:
            status = 'HOLD_CITATION_COLLISION_UNRESOLVED'
        elif study in campaign_ids:
            status = 'HOLD_CROSS_PUBLICATION_CAMPAIGN_REVIEW'
        elif study in internal_ids:
            status = 'HOLD_INTERNAL_CAMPAIGN_REVIEW'
        else:
            status = 'NO_CONFIRMED_PUBLICATION_MATCH_CAMPAIGN_UNVERIFIED'
        pr = pub_matches.get(study, {})
        flags = []
        for section in ['campaign_reviews', 'internal_reviews', 'source_notes']:
            for x in decisions[section]:
                if study in [x['study_id'], x.get('other_study_id')]:
                    flags.append(x.get('status', section))
        study_rows.append(dict(
            study_id=study, original_citation=citation,
            source_type=source_type(citation, study),
            original_csv_data_row=int(bibliography.loc[bibliography['Study ID'] == study,
                                                      'original_csv_data_row'].iloc[0]),
            citation_identity_key=cited_key[study],
            label_year=year(study), citation_year=year(citation),
            label_citation_year_disagreement=bool(year(study) and year(study) != year(citation)),
            networks=g['net.id'].nunique(), original_network_ids=joined(g['net.id']),
            link_rows=len(lg), bats=lg['animal.accepted.species'].nunique(),
            coordinate_pairs=len(lg[['latitude', 'longitude']].drop_duplicates()),
            countries=joined(g.country), localities=joined(g.locality),
            s1_single_year_values=joined(g.year),
            publication_match_source=pr.get('old_source', ''),
            publication_match_id=pr.get('old_id', ''),
            publication_match_basis=pr.get('basis', ''),
            admission_status=status, flags=joined(flags),
            verified_field_independent=False,
            independence_reason='No affirmative source/campaign independence certification in this source-only audit.',
            source_note=notes_by_id.get(study, {}).get('basis', '')))
    studies = pd.DataFrame(study_rows)
    assert len(studies) == 62 and studies.study_id.is_unique
    assert studies.link_rows.sum() == 1917 and studies.networks.sum() == 100
    assert not studies.verified_field_independent.any()
    dump_csv(studies, out, 'study_admission_status.csv')
    dump_csv(pd.DataFrame(decisions['internal_reviews']), out, 'internal_citation_campaign_reviews.csv')
    dump_csv(pd.DataFrame(decisions['source_notes']), out, 'source_identity_notes.csv')
    dump_csv(census.merge(studies[['study_id', 'admission_status', 'verified_field_independent']],
                         left_on='study.id', right_on='study_id', validate='many_to_one'),
             out, 'all_100_network_admission_ledger.csv')
    dump_csv(links.merge(studies[['study_id', 'admission_status', 'publication_match_source',
                                 'publication_match_id', 'verified_field_independent']],
                        left_on='study.id', right_on='study_id', validate='many_to_one'),
             out, 'all_1917_link_source_admission_ledger.csv')

    match_studies = studies[studies.study_id.isin(pub_matches)]
    collisions = studies[studies.citation_identity_key.duplicated(keep=False)]
    dump_csv(collisions, out, 'internal_identical_citation_collision.csv')
    summary = dict(
        audit='B65A_SOURCE_PROVENANCE_ONLY',
        fixed_universe=dict(links=1917, bats=92, networks=100, study_ids=62, coordinate_pairs=74),
        bibliography=dict(original_keys=247, focal_exact_key_matches=62, missing_focal_keys=0,
                          neo_references=169, aziz_database_reference_labels=311,
                          aziz_bibliography_lines=312, pair_diagnostics=len(scores_frame)),
        decoding=decoding,
        confirmed_same_publication_studies=len(match_studies),
        same_publication_studies_by_old_source=dict(Counter(x['old_source'] for x in pub_matches.values())),
        same_publication_networks=int(match_studies.networks.sum()),
        same_publication_link_rows=int(match_studies.link_rows.sum()),
        studies_without_confirmed_publication_match=int((~studies.study_id.isin(pub_matches)).sum()),
        original_distinct_focal_citation_strings=int(studies.original_citation.nunique()),
        internal_citation_collision_study_ids=collisions.study_id.tolist(),
        admission_status_counts={k:int(v) for k,v in studies.admission_status.value_counts().items()},
        verified_field_independent_studies=0,
        source_type_counts={k:int(v) for k,v in studies.source_type.value_counts().items()},
        aziz_label_bibliography_candidate_status_counts={k:int(v) for k,v in azlabels.citation_lookup_status.value_counts().items()},
        biological_effects_run=False,
        gate_changes=False,
        caution='No confirmed citation match is not field independence; all raw study IDs are provisional provenance keys.',
    )
    (out / 'summary.json').write_text(json.dumps(summary, indent=2, ensure_ascii=False) + '\n')
    code_path = Path(__file__).resolve()
    code_label = str(code_path.relative_to(root)) if code_path.is_relative_to(root) else str(code_path)
    manifest.append(dict(path=code_label,
                         sha256=sha(Path(__file__).read_bytes()), role='REPLAY_CODE'))
    (out / 'source_manifest.json').write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + '\n')
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == '__main__':
    main()
