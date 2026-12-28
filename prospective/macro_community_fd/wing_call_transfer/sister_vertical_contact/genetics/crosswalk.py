"""Rebuild the source-level genetic/vertical crosswalk. Usage: python crosswalk.py CACHE_DIR

Reads released species-level counts and public supplement without calling genotypes.
The shared archives and the dated strict sister roster are pinned in the repository.
"""
import argparse
from hashlib import sha256
from pathlib import Path
import re

from lxml import etree
import numpy as np
from openpyxl import load_workbook
import pandas as pd
import pypdf
import requests

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
CHECKED = BASE / 'foraging_transfer/lagged_activity'
SOURCES = {
    'bats.csv':('https://zenodo.org/api/records/4265167/files/Bats.csv/content','5e09a20dbc80d9405f522a576d42f85c4b8f0a19d35dda8c50f8a26135b0fa14'),
    'raw.csv':('https://zenodo.org/api/records/4265167/files/Bats_Unconsolidated.csv/content','2fc73130d23ae4bbc173ce2c7d92bad50a171eb8887b9af64d1f22d88d26a902'),
    'fg2.xlsx':('https://media.springernature.com/full/springer-static/esm/art%3A10.1186%2Fs12862-018-1289-8/MediaObjects/12862_2018_1289_MOESM2_ESM.xlsx','7b0fba65beca38dc7c471e4e7991d2f4be5df3de4bb68f27c189093ff3a871d8'),
    'bdffp.xml':('https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0274637&type=manuscript','dac1ab757a26167f45185b45753d31cd8cd98c4d23cd35a217a9c74790ddd599'),
    'noct_append.pdf':('https://zenodo.org/api/records/4978592/files/Noctilio_manuscript_AppendixOnlineUpdated_7May2013.pdf/content','7833e65dcae722e718004d40fc2dd37f416c9ad9745235cc4b6d4fc41e941f78')
}


def get_sources(cache):
    cache.mkdir(parents=True,exist_ok=True)
    for name,(url,digest) in SOURCES.items():
        target=cache/name
        if not target.exists():
            r=requests.get(url,timeout=90)
            r.raise_for_status()
            if sha256(r.content).hexdigest()!=digest:
                raise ValueError('Unexpected source version: '+url)
            target.write_bytes(r.content)
        if sha256(target.read_bytes()).hexdigest()!=digest:
            raise ValueError('Unexpected local input: '+str(target))


def save(frame, name):
    frame.to_csv(HERE/name,index=False,lineterminator='\n',float_format='%.9g')


def time_use(matched,archive):
    # Same tower, date and verified recording hour in both strata. Published
    # nightly date starts in the evening; post-midnight hours retain that night.
    rng=np.random.default_rng(20261203)
    draws=4999
    rows=[]
    simulations=[]
    for (date,station),windows in archive.groupby(['date','station']):
        hours=windows.sort_values('time').time
        same=matched[(matched.date==date)&(matched.station==station)]
        for layer in ['pooled','above','below','pooled_condition_on_layer']:
            events=same if layer.startswith('pooled') else same[same.layer==layer]
            freq=pd.crosstab(events.time,events.MANUAL_ID).reindex(
                index=hours,columns=['pteali','pterub'],fill_value=0).to_numpy()
            na,nb=freq.sum(axis=0)
            row=dict(date=date,station=station,layer=layer,hours=len(hours),alitonus=na,rubiginosus=nb)
            null=None
            if min(na,nb)>0 and len(hours)>=2:
                row['time_overlap']=np.minimum(freq[:,0]/na,freq[:,1]/nb).sum()
                pooled=freq.sum(axis=1)
                # Conditional diagnostic, exchange labels among recorded passes
                # within this tower/night/stratum while retaining hourly activity
                # and both species totals. Repeated passes need not be independent.
                if layer=='pooled_condition_on_layer':
                    a=np.zeros((draws,len(hours)),dtype=int)
                    for _,subset in events.groupby('layer'):
                        perhour=subset.groupby('time').size().reindex(hours,fill_value=0).to_numpy()
                        n_first=int(subset.MANUAL_ID.eq('pteali').sum())
                        a+=rng.multivariate_hypergeometric(perhour,n_first,size=draws)
                else:
                    a=rng.multivariate_hypergeometric(pooled,int(na),size=draws)
                null=np.minimum(a/na,(pooled-a)/nb).sum(axis=1)
                row['exchangeable_mean']=null.mean()
            rows.append(row)
            simulations.append(null)
    units=pd.DataFrame(rows)
    save(units,'nightly_time_units.csv')
    summary=[]
    for layer in ['pooled','pooled_condition_on_layer','above','below']:
        for threshold in [1,3,5,10]:
            unit=units[(units.layer==layer)&(units.alitonus>=threshold)&(units.rubiginosus>=threshold)&(units.hours>=2)]
            row=dict(layer=layer,minimum_per_species=threshold,tower_nights=len(unit),nights=unit.date.nunique())
            if len(unit):
                actual=unit.groupby('date').time_overlap.mean().mean()
                simulated=np.vstack([np.vstack([simulations[i] for i in block.index]).mean(axis=0)
                                    for _,block in unit.groupby('date')]).mean(axis=0)
                row.update(time_overlap=actual,conditional_mean=simulated.mean(),
                           null_q025=np.quantile(simulated,.025),null_q975=np.quantile(simulated,.975),
                           p_separation=(1+sum(simulated<=actual+1e-12))/(draws+1))
            summary.append(row)
    save(pd.DataFrame(summary),'time_summary.csv')


def pteronotus(cache):
    bat=pd.read_csv(cache/'bats.csv')
    all_counts=bat[bat.Bat.isin(['pteali','pterub'])].pivot_table(index='Bat',columns='Canopy',values='Number',aggfunc='sum')
    labels=pd.read_csv(CHECKED/'file_positions.csv.gz')
    raw=pd.read_csv(cache/'raw.csv')
    raw=raw[raw.MANUAL_ID.str.lower().isin(['pteali','pterub'])].copy()
    raw=raw.merge(labels,left_on=['IN.FILE','Position_color'],right_on=['file','position'],validate='many_to_one')
    raw=raw[raw.unique_match].copy()
    raw['time']=pd.to_datetime(raw.DATE+' '+raw.TIME,format='%d/%m/%Y %H:%M:%S').dt.floor('h')
    raw[['layer','station']]=raw.position.str.split('.',expand=True,regex=False)
    archive=pd.read_csv(CHECKED/'recording_checked/paired_windows.csv.gz')
    archive=archive[archive.landscape=='Nouragues'][['station','date','hour']].drop_duplicates()
    hour=archive.hour + 24*(archive.hour<12)
    archive['time']=pd.to_datetime(archive.date)+pd.to_timedelta(hour,unit='h')
    matched=raw.merge(archive,on=['station','time'],validate='many_to_one')
    assert len(archive)==124
    time_use(matched,archive)
    counts=matched.groupby(['MANUAL_ID','layer']).size().unstack().fillna(0)
    nightly=matched.groupby(['date','MANUAL_ID','layer']).size().unstack(fill_value=0)
    idx=pd.MultiIndex.from_product([sorted(archive.date.unique()),['pteali','pterub']],names=nightly.index.names)
    nightly=nightly.reindex(idx,fill_value=0).reset_index()
    nightly['tower_hours']=nightly.date.map(archive.groupby('date').size())
    save(nightly,'paired_nights.csv')

    def metric(forest,scope,a_low,a_high,b_low,b_high):
        pa=a_high/(a_low+a_high); pb=b_high/(b_low+b_high)
        return dict(forest=forest,sample=scope,alitonus_low=a_low,alitonus_high=a_high,
                    rubiginosus_low=b_low,rubiginosus_high=b_high,alitonus_upper=pa,rubiginosus_upper=pb,
                    rubiginosus_minus_alitonus_pp=100*(pb-pa),two_layer_overlap=1-abs(pb-pa))

    def guiana(frame,sample):
        return metric('Nouragues',sample,*frame.loc['pteali',['below','above']],*frame.loc['pterub',['below','above']])
    results=[guiana(all_counts,'published_counts'),guiana(counts,'matched_files_and_paired_hours')]
    xml=etree.parse(str(cache/'bdffp.xml'))
    source={}
    for row in xml.xpath('//table-wrap[@id="pone.0274637.t001"]//tr'):
        cells=[' '.join(' '.join(c.itertext()).split()) for c in row.xpath('./td')]
        if len(cells)>3 and cells[1] in ['Pteronotus alitonus','Pteronotus cf. rubiginosus']:
            source[cells[1]]=[int(x.replace(',','')) for x in cells[2:8]]
    for i,sample in enumerate(['secondary','edge','primary']):
        a,b=source['Pteronotus alitonus'],source['Pteronotus cf. rubiginosus']
        results.append(metric('BDFFP',sample,a[i],a[i+3],b[i],b[i+3]))
    save(pd.DataFrame(results),'pteronotus_layers.csv')

    sheet=load_workbook(cache/'fg2.xlsx',read_only=True,data_only=True).active
    rows=[]
    for cells in sheet.iter_rows(min_row=3,max_col=2):
        if cells[1].value not in ['MA','SC','PA','MG']:
            continue
        # Authors flag both nuclear-admixed and mtDNA-discordant samples in bold.
        # The formatting alone does not distinguish the two flags.
        rows.append((cells[1].value,bool(cells[1].font.bold)))
    caves=pd.DataFrame(rows,columns=['cave','flag_either']).groupby('cave').flag_either.agg(['size','sum']).reset_index()
    caves.columns=['cave','genotyped','nuclear_or_mt_flagged']
    assert caves.genotyped.sum()==748 and caves.nuclear_or_mt_flagged.sum()==36
    save(caves,'pteronotus_caves.csv')


def noctilio(cache):
    text='\n'.join(page.extract_text() for page in pypdf.PdfReader(cache/'noct_append.pdf').pages)
    records=[l.strip() for l in text.splitlines() if re.match(r'^N\. (albiventris|leporinus)\d\s',l)]
    rows=[]
    for line in records:
        cells=line.split()
        # Every sample has a two-token museum/tissue ID. Anchor the four marker
        # accession columns and the AFLP symbol at the right edge of the row.
        assert cells[2].isupper() and re.fullmatch(r'[0-9]+',cells[3]), line
        sp=re.sub(r'\d+$','',cells[1])
        rows.append(dict(species=sp,specimen=' '.join(cells[2:4]),locality=' '.join(cells[4:-5]),aflp=cells[-1] not in ['—','–','-']))
    frame=pd.DataFrame(rows)
    assert not frame.specimen.duplicated().any()
    assert not frame.locality.str.contains('French Guiana|Paracou',case=False).any()
    summary=frame.groupby(['locality','species']).aflp.agg(['size','sum']).reset_index()
    summary.columns=['published_country_and_locality','species','specimens','aflp_specimens']
    save(summary,'noctilio_localities.csv')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cache',type=Path)
    args=parser.parse_args()
    get_sources(args.cache)
    pteronotus(args.cache)
    noctilio(args.cache)
