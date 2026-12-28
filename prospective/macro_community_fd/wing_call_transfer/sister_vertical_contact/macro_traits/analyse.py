"""Rebuild the documented sister-pair coverage and auxiliary contrasts.

Run with Python, pandas, numpy, requests and python-docx. Pass a cache directory
for the six public, checksum-verified source files; existing files are reused.
No primary height observations or genomic outcomes are fitted here.
"""
import argparse
from hashlib import sha256
from itertools import product
from pathlib import Path
from io import BytesIO
import re
from zipfile import ZipFile
import numpy as np
import pandas as pd
import requests
from docx import Document

HERE = Path(__file__).resolve().parent
INPUT = HERE.parent.parent / 'sister_species_layers/sisters.csv'
FILES = {
    'wings.csv': (39765382,'dfadfbccfbfd2753908e28e9db230dd61fe60d00634d58a018a4dcae91f76920'),
    'voice.csv': (38642864,'22381fc194772a55190d463278dee95707d7d3ca5e84a60e980c8c7bd18f3604'),
    'spatial.csv': (38642879,'4023bf44dee492c3893eb6df87b2571b00f02cab19eee8a7a917ecd047e48092'),
    'elton.txt': (5631084,'51acbe6215b3c1f742463ff3fb37ef607150c052e0f7a9dc0d97fcaca61d3f76'),
    'wingcall.docx': (38489210,'26b91f750fe8f1c37701cb08ecac56918664d28b5be3b7369cc95a54cf49c233'),
}

def fetch(cache):
    cache.mkdir(parents=True, exist_ok=True)
    for name, (number, digest) in FILES.items():
        path = cache / name
        if not path.exists():
            response = requests.get(f'https://ndownloader.figshare.com/files/{number}', timeout=45)
            response.raise_for_status()
            assert sha256(response.content).hexdigest() == digest, name
            path.write_bytes(response.content)
        assert sha256(path.read_bytes()).hexdigest() == digest, name
    path = cache / 'conenna.csv'
    digest = '5c21f59c45b970047edf040a9702cbdf72c8cf5a5aa8c4f3da62d41e19826023'
    if not path.exists():
        url = 'https://datadryad.org/api/v2/versions/101745/download'
        response = requests.get(url, timeout=60)
        response.raise_for_status()
        with ZipFile(BytesIO(response.content)) as archive:
            data = archive.read('conenna_et_al_2021_trait_data_csv.csv')
        assert sha256(data).hexdigest() == digest
        path.write_bytes(data)
    assert sha256(path.read_bytes()).hexdigest() == digest

def species(name):
    return name.strip().lower().replace(' ', '_')

def write(frame, name):
    frame.to_csv(HERE / name, index=False, float_format='%.10g', lineterminator='\n')

def sources(cache):
    rows = []
    for file_name, field, unit in [('wings.csv','AspectRatioIndex','digit_index'),
                                   ('voice.csv','CallPeakFrequency','PF')]:
        data = pd.read_csv(cache / file_name)
        data = data.loc[data.verbatimTraitName.eq(field)].copy()
        data['value'] = pd.to_numeric(data.verbatimTraitValue,errors='coerce')
        data = data.loc[data.value.gt(0)]
        if unit == 'PF':
            # One unit per species, report and context; avoid weighting a survey
            # merely because its reference occurs in several rows.
            data = (data.groupby(['verbatimScientificName','ShortReference','verbatimTraitMethod'],
                                 as_index=False,dropna=False).value.median())
        for taxon, val in data.groupby('verbatimScientificName').value.median().items():
            rows.append(('EuroBaTrait',species(taxon),unit,val))
    doc = Document(cache / 'wingcall.docx')
    vals = []
    for row in doc.tables[0].rows[1:]:
        cells = [''.join(r.text for p in c.paragraphs for r in p.runs
                         if not r.font.superscript).strip() for c in row.cells]
        # Restrict to the author's primary binomial and strip citations carried
        # in superscript. Never parse an unrecognised species as another taxon.
        taxon = species(cells[0].split(' (')[0])
        if not re.fullmatch('[a-z]+_[a-z]+',taxon):
            continue
        vals.append((taxon,cells[3],cells[7],cells[9].strip().lower()))
    zou = pd.DataFrame(vals,columns=['species','AR','PF','context'])
    for feat in ('AR','PF'):
        z = zou[['species','context',feat]].copy()
        z[feat] = pd.to_numeric(z[feat],errors='coerce')
        z = z[z[feat].gt(0)].groupby(['species','context'],as_index=False)[feat].median()
        for taxon,val in z.groupby('species')[feat].median().items():
            rows.append(('Zou',taxon,feat,val))
    raw = pd.read_csv(cache/'conenna.csv',encoding='cp1252')
    assert len(raw)==915 and raw.Binomial2019.is_unique
    raw['species'] = raw.Binomial2019.map(species)
    for field,col in [('aspect.ratio','AR'),('peak.f','PF')]:
        for taxon,val in raw.loc[raw[field]>0,['species',field]].itertuples(index=False):
            rows.append(('Conenna',taxon,col,val))
    pairs = pd.read_csv(INPUT)
    tips = pd.DataFrame({'species':sorted(set(pairs.a)|set(pairs.b))})
    keep = ['species','Binomial2019','body.mass','forearm.length','forearm.length_ref','aspect.ratio','aspect.ratio_ref','wing.loading','wing.loading_ref','peak.f','peak.f_ref','duration','duration_ref']
    write(tips.merge(raw[keep],on='species',how='left',validate='one_to_one'),'conenna_species.csv')
    heights = pd.read_csv(cache / 'spatial.csv')
    heights = heights[heights.verbatimTraitName.eq('PropFlightAtHeight')].copy()
    heights['species'] = heights.verbatimScientificName.map(species)
    available = set(heights.species)
    overlaps = pairs[pairs.a.isin(available) & pairs.b.isin(available)]
    both = set(overlaps.a) | set(overlaps.b)
    cols = ['species','verbatimTraitValue','verbatimTraitMethod','verbatimTraitUnit',
            'verbatimN1','verbatimN1Unit','ShortReference','AdditionalInfo1']
    write(heights.loc[heights.species.isin(both),cols], 'europe_height_matches.csv')
    return pd.DataFrame(rows,columns=['source','species','trait','value'])

def auxiliary_pairs(sisters, traits):
    src = traits.pivot(index=['species','source'],columns='trait',values='value')
    rows = []
    for pair in sisters.itertuples():
        for source in ('Conenna','PR104','Zou','EuroBaTrait'):
            v = {}
            for suffix in ('a','b'):
                taxon = getattr(pair,suffix)
                for trait in ('AR','PF'):
                    k = f'{trait}_{suffix}'
                    if source == 'PR104':
                        v[k] = getattr(pair,k)
                    elif (taxon,source) in src.index:
                        v[k] = src.loc[(taxon,source),trait]
                    else:
                        v[k] = np.nan
            for side in ('a','b'):
                idx = (getattr(pair,side),source)
                v['digit_index_'+side] = src.loc[idx,'digit_index'] if idx in src.index else np.nan
            rows.append({'a':pair.a,'b':pair.b,'source':source,**v})
    return pd.DataFrame(rows)

def association(data, age):
    d = data.dropna(subset=['AR_a','AR_b','PF_a','PF_b']).copy()
    wing = np.log(d.AR_b.to_numpy()/d.AR_a.to_numpy())/np.sqrt(2*d[age].to_numpy())
    voice = np.log(d.PF_b.to_numpy()/d.PF_a.to_numpy())/np.sqrt(2*d[age].to_numpy())
    use = np.isfinite(wing*voice) & (wing*voice != 0)
    wing,voice = wing[use],voice[use]
    count = len(wing)
    if count < 3:
        return count, np.nan, np.nan, 0
    dot = wing*voice
    obs = abs(dot.sum())
    cosine = dot.sum()/np.sqrt((wing@wing)*(voice@voice))
    if count <= 18:
        null = np.array([np.dot(sign,dot) for sign in product((-1,1),repeat=count)])
        p = np.mean(abs(null)>=obs-1e-12)
    else:
        rng = np.random.default_rng(717)
        null = rng.choice([-1,1],size=(99999,count))@dot
        p = (1+np.sum(abs(null)>=obs-1e-12))/(1+len(null))
    return count, cosine, p, len(null)

def substrates(cache, sisters):
    traits = pd.read_csv(cache/'elton.txt',sep='\t',encoding='latin1')
    traits = traits[traits.Scientific.notna()].copy()
    traits['taxon'] = traits.Scientific.map(species)
    lookup = traits.set_index('taxon')
    assert lookup.index.is_unique
    d = sisters[['a','b','family']].copy()
    for side in ('a','b'):
        for column,suffix in [('ForStrat-Value','strate'),('ForStrat-Certainty','evidence')]:
            d[side+'_'+suffix] = d[side].map(lookup[column])
    write(d,'foraging_substrates.csv')
    scores = []
    for label,subset in [('all_exact',d),('both_code_A',d[d.a_evidence.eq('A') & d.b_evidence.eq('A')])]:
        s = subset.dropna(subset=['a_strate','b_strate'])
        names = s.a.tolist()+s.b.tolist()
        raw = np.array(s.a_strate.tolist()+s.b_strate.tolist())
        genera = np.array([n.split('_')[0] for n in names])
        groups = [np.flatnonzero(genera==g) for g in np.unique(genera)]
        groups = [ix for ix in groups if len(set(raw[ix]))>1]
        n = len(s)
        obs = (raw[:n]==raw[n:]).sum()
        rng = np.random.default_rng(717)
        null = []
        for _ in range(9999):
            draw = raw.copy()
            for ix in groups: draw[ix] = rng.permutation(raw[ix])
            null.append((draw[:n]==draw[n:]).sum())
        scores.append([label,n,obs,len(groups),np.mean(null),np.quantile(null,.025),np.quantile(null,.975),(1+np.sum(np.array(null)>=obs))/10000])
    write(pd.DataFrame(scores,columns=['coverage','pairs','matched','mutable_genera','null_mean_matched','lo95','hi95','p_more_matched']), 'substrate_null.csv')

def main(cache):
    fetch(cache)
    s = pd.read_csv(INPUT)
    assert len(s)==159 and len(set(s.a)|set(s.b))==318
    traits = sources(cache)
    pair = auxiliary_pairs(s,traits)
    write(pair,'trait_pairs_by_source.csv')
    all_matches = pair.dropna(subset=['AR_a','AR_b','PF_a','PF_b']).merge(s[['a','b','family','age_ma','age05_ma','age95_ma','shared','markers_a','markers_b']],on=['a','b'],validate='many_to_one')
    primary = all_matches[all_matches.source.eq('Conenna')].copy()
    union = all_matches.drop_duplicates(['a','b'],keep='first')
    original = all_matches[~all_matches.source.eq('Conenna')].drop_duplicates(['a','b'],keep='first')
    write(union, 'joint_traits.csv')
    rows = []
    sets = {'all':primary,'both_markers_and_overlap':primary[(primary.shared>0)&(primary.markers_a>0)&(primary.markers_b>0)],'all_sources_priority':union,'PR104_Zou':original}
    for f in primary.family.unique(): sets['omit_'+f]=primary[primary.family!=f]
    for name,data in sets.items():
        for age in (['age_ma','age05_ma','age95_ma'] if name=='all' else ['age_ma']):
            rows.append([name,age,*association(data,age)])
    write(pd.DataFrame(rows,columns=['sample','age_column','nonzero_splits','contrast_cosine','p_two_sided','flips']), 'traits_null.csv')
    substrates(cache,s)
    fig = pd.read_csv(HERE/'rex_figures_species.csv')
    records = []
    for (forest,season),d in fig.groupby(['forest','season']):
        taxa = set(d.species_reported)
        picked = s[s.a.isin(taxa)&s.b.isin(taxa)]
        records.append([forest,season,len(taxa),len(picked),' | '.join(picked.a+' / '+picked.b)])
    write(pd.DataFrame(records,columns=['forest','season','species_in_figure','paired_splits','pairs']), 'rex_pair_coverage.csv')

if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('cache',type=Path,help='directory for original downloaded evidence files')
    main(parser.parse_args().cache)
