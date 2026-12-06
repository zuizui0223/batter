#!/usr/bin/env python3
"""Source-only audit of eight original studies outside the frozen S1 cohort.

No fulltext searches, effects, taxonomy repairs, or addition to the fixed62.
"""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import unicodedata

import pandas as pd


NAMES=['Bollen 2000','Brito 2010','M_SD_022','Mikich 2002','Moraes Weber 2011',
       'Munster 2008','Passos 2003','Sanchez 2012']
DECISIONS={
 'Bollen 2000': dict(status='HOLD_CROSS_PUBLICATION_CAMPAIGN_REVIEW',
   old_source='Aziz', old_ids='bollen and van elsacker, 2002 | bollen et al., 2004',
   old_bibliography_rows='27 | 28',
   basis='Study label2000 cites Bollen2002 thesis. Same Sainte Luce littoral-forest programme as Bollen and van Elsacker2002 and Bollen etal2004; thesis-to-paper data origin unresolved. Not a same-publication match.',
   label_note='Original Study ID year2000 differs from full thesis citation year2002; retain both.'),
 'Brito 2010': dict(status='NO_CONFIRMED_PUBLICATION_MATCH_CAMPAIGN_UNVERIFIED',
   basis='Full citation has no confirmed match in fixed169 NeoBat citations or312 Aziz bibliography lines; original site Doutor Caargo, Parana/year2008. No independent field-data certification.'),
 'M_SD_022': dict(status='HOLD_SOURCE_ORIGIN_AND_CAMPAIGN_REVIEW', old_source='NeoBat', old_ids='BPR120',
   basis='Opaque ID cites Silva etal2002 book chapter on two bird communities. Original bat network site Intervales and Saibadela/year2000, close to Passos2003/BPR120 at Intervales1999-2000 and sharing W.R.Silva. Bat-record origin and source/campaign relationship unresolved; not an exact publication match.'),
 'Mikich 2002': dict(status='EXCLUDE_CONFIRMED_PUBLICATION_OVERLAP',old_source='NeoBat',old_ids='BPR101',
   basis='Same Portuguese title, author, year and Revista Brasileira de Zoologia19:239-249. Original Vila Rica/year1997 agrees with NeoBat site and1996-1997 sampling.',
   additional_campaign_candidate='NeoBat BPR102 Mikich etal2003 same Vila Rica, but2000-2002 experiment; exact-source exclusion already sufficient.'),
 'Moraes Weber 2011': dict(status='NO_CONFIRMED_PUBLICATION_MATCH_CAMPAIGN_UNVERIFIED',
   basis='Full citation has no confirmed match; original Santa Maria, Rio Grande do Sul/year2005. No independent field-data certification.'),
 'Munster 2008': dict(status='NO_CONFIRMED_PUBLICATION_MATCH_CAMPAIGN_UNVERIFIED',
   basis='Thesis citation has no confirmed match; original Salto Morato/year2008. Other southern Brazilian studies are not assumed to be the same campaign from broad region alone.'),
 'Passos 2003': dict(status='EXCLUDE_CONFIRMED_PUBLICATION_OVERLAP',old_source='NeoBat',old_ids='BPR120',
   basis='Same title and allfour authors, year and journal. NeoBat full citation supplies20:511-517; original Intervales/year2000 agrees with NeoBat sampling1999-2000.'),
 'Sanchez 2012': dict(status='NO_CONFIRMED_PUBLICATION_MATCH_CAMPAIGN_UNVERIFIED',
   basis='Full citation has no confirmed match; two original sites Iguazu and Las Capillas/year2007. Shared coauthor Giannini with BPR047 alone is not campaign identity: existing source is Sierra de San Javier1994-1996. No independent field-data certification.')
}


def norm(s):
    return ' '.join(re.sub('[^a-z0-9]+',' ',unicodedata.normalize('NFKD',str(s)).encode('ascii','ignore').decode().lower()).split())


def rooted(path, root):
    return path.resolve() if path.is_absolute() else (root/path).resolve()


def path_label(path, root):
    return str(path.relative_to(root)) if path.is_relative_to(root) else str(path)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path.cwd(),help='Repository root.')
    parser.add_argument('--source',type=Path,required=True,
                        help='Extracted source CSV directory; relative to --root.')
    parser.add_argument('--provenance',type=Path,required=True,
                        help='Bibliography/provenance CSV directory; relative to --root.')
    parser.add_argument('--out',type=Path,required=True,
                        help='Output directory; relative to --root.')
    args=parser.parse_args()
    root=args.root.resolve()
    source=rooted(args.source,root)
    provenance=rooted(args.provenance,root)
    out=rooted(args.out,root)
    out.mkdir(parents=True,exist_ok=True)
    paths={
      'original_refs':root/'prospective/macro_layered_sdm/sources/b65a/fricke_network_references.csv',
      'metadata':source/'all_original_network_metadata.csv',
      'whole_identified_positive':source/'net_long_whole_original_exact_bat_positive.csv',
      'neo_refs':provenance/'neobat_169_references.csv',
      'aziz_bib':provenance/'aziz_312_bibliography_lines.csv',
      'aziz_labels':provenance/'aziz_311_reference_labels.csv',
      'fixed62':provenance/'study_admission_status.csv'
    }
    manifest={k:dict(path=path_label(p,root),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for k,p in paths.items()}
    assert manifest['original_refs']['sha256']=='f760ba9d7d9f5111e9e4e77f2b8ce1d0b04b6ee329d3e0b9107d869a2ed1882d'
    refs=pd.read_csv(paths['original_refs'],encoding='mac_roman',dtype=str,keep_default_na=False)
    meta=pd.read_csv(paths['metadata'],dtype=str,keep_default_na=False)
    pos=pd.read_csv(paths['whole_identified_positive'],dtype=str,keep_default_na=False)
    neo=pd.read_csv(paths['neo_refs'],dtype=str,keep_default_na=False)
    az=pd.read_csv(paths['aziz_bib'],dtype=str,keep_default_na=False)
    azlabels=pd.read_csv(paths['aziz_labels'],dtype=str,keep_default_na=False)
    fixed=pd.read_csv(paths['fixed62'],dtype=str,keep_default_na=False)
    assert not set(NAMES)&set(fixed.study_id)
    assert set(pos['study.id'])-set(fixed.study_id)==set(NAMES)
    old=[('NeoBat',r.RefCode,r.Reference) for r in neo.itertuples()]
    old += [('Aziz_bibliography',r.bibliography_row,r.Reference) for r in az.itertuples()]
    records=[]; scores=[]; evidence=[]
    for study in NAMES:
        citation=refs.loc[refs['Study ID']==study,'Reference'].item()
        decision=DECISIONS[study]
        g=meta[meta['study.id']==study]; p=pos[pos['study.id']==study]
        r=dict(study_id=study,original_citation=citation,**decision,
               identified_original_positive_rows=len(p),
               unique_original_id_pairs=len(p.drop_duplicates(['net.id','animal.id','plant.id'])),
               exact_bats=p.bat.nunique(),networks=p['net.id'].nunique(),
               original_network_ids=' | '.join(sorted(p['net.id'].unique())),
               countries=' | '.join(sorted(g.locality.unique())),
               sites=' | '.join(sorted(g['locality.id'].unique())),
               original_single_years=' | '.join(sorted(g.year.unique())),
               admitted_field_independent=False,added_to_fixed_s1=False)
        records.append(r)
        sw={w for w in norm(citation).split() if len(w)>3}
        for source,oid,oc in old:
            ow={w for w in norm(oc).split() if len(w)>3}
            scores.append(dict(study_id=study,old_source=source,old_id=oid,
                               citation_word_jaccard=len(sw&ow)/max(1,len(sw|ow))))
        if decision.get('old_source')=='NeoBat':
            for oid in decision['old_ids'].split(' | '):
                evidence.append(dict(study_id=study,old_source='NeoBat',old_id=oid,
                    original_citation=citation,old_citation=neo.loc[neo.RefCode==oid,'Reference'].item(),
                    status=decision['status'],basis=decision['basis']))
        elif decision.get('old_source')=='Aziz':
            labels=decision['old_ids'].split(' | ')
            for oid,label in zip(decision['old_bibliography_rows'].split(' | '),labels):
                assert label in set(azlabels.reference)
                evidence.append(dict(study_id=study,old_source='Aziz',old_id=label,
                    original_citation=citation,old_citation=az.loc[az.bibliography_row==oid,'Reference'].item(),
                    status=decision['status'],basis=decision['basis']))
    frame=pd.DataFrame(records).fillna('')
    frame.to_csv(out/'supplemental8_source_ledger.csv',index=False)
    pd.DataFrame(evidence).to_csv(out/'supplemental8_reviewed_pairs.csv',index=False)
    pd.DataFrame(scores).to_csv(out/'supplemental8_all_citation_diagnostics.csv',index=False)
    summary=dict(scope='SUPPLEMENTAL_EIGHT_ORIGINAL_STUDIES_NOT_ADDED_TO_FIXED_S1',
                 source_ids=NAMES,counts=dict(Counter(frame.status)),
                 identified_original_positive_rows=int(frame.identified_original_positive_rows.sum()),
                 exact_publication_exclusions=['Mikich 2002','Passos 2003'],
                 geographic_independence_claims=0,verified_independent_studies=0,
                 caution='New country or source label is not independent new field evidence. Madagascar Bollen and Intervales M_SD_022 remain campaign/source-origin holds.',
                 fulltext_searches_performed=False,effects_computed=False,fixed62_modified=False,
                 source_manifest=manifest)
    # Narrow source-identity diagnostic: same-sized matrices are not necessarily
    # identical. This is not an ecological similarity effect or an admission.
    identity_columns=['animal.id','plant.id','value']
    msa=Counter(map(tuple,pos.loc[pos['study.id']=='M_SD_022',identity_columns].to_numpy()))
    psb=Counter(map(tuple,pos.loc[pos['study.id']=='Passos 2003',identity_columns].to_numpy()))
    summary['m_sd_022_passos_source_identity_check']=dict(
        positive_rows_each=[sum(msa.values()),sum(psb.values())],
        exact_raw_record_multiset_equal=msa==psb,
        matching_original_animal_plant_value_triples=sum((msa&psb).values()),
        conclusion='Different positive matrices; overlapping site/year/authors justify a source-origin hold, not a claim that all29 rows are duplicates.')
    (out/'supplemental8_source_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
    print(frame[['study_id','status','identified_original_positive_rows','networks','countries']].to_csv(index=False))


if __name__=='__main__':
    main()
