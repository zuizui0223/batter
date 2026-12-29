"""Recover numeric plant inventories from source tables, independently of bat diet.
Run with path to independently retrieved PDF-to-text and web table representations.
Raw copyrighted documents are not redistributed. Source row locators retained.
"""
import re, html, sys, unicodedata, hashlib
from pathlib import Path
import pandas as pd
P=Path(__file__).parent; R=Path(sys.argv[1]); F=Path(sys.argv[2]); I=P/'inputs'
N=r'\d+(?:[.,]\d+)?'
def match(line,n):
 m=re.match(r'^\s*(.*?)\s+(' + r'\s+'.join([N]*n) + r')\s*$',line)
 return (m[1].strip(),m[2].split()) if m else None
def get(n):return (R/n).read_text().splitlines()
def num(v):return float(v.replace(',','.'))
def name(s):
 s=unicodedata.normalize('NFKD',str(s));s=''.join(c for c in s if not unicodedata.combining(c)).lower().strip()
 m=re.match(r'^([a-z][a-z-]*)\s+([a-z][a-z-]*)(?:\s|$|\()',s)
 if not m or m[2] in ['sp','spp','cf','aff','indet','unknown','species','ni','na','hybrid','var','subsp']:return None
 return m[1]+' '+m[2]
rows=[]
def add(f,scope,src,plot,raw,weight,unit,loc,correct=None,ba=None,extra=None):
 plant=name(correct if correct else raw)
 rows.append(dict(forest=f,scope=scope,source=src,plot=plot,plant_raw=raw,plant=plant,weight=weight,unit=unit,source_locator=loc,explicit_repair=correct,basal_area=ba,extra=extra))
exact='named_forest_historical';near='adjacent_forest';partial='named_partial_inventory'
rio=get('riodoce.txt');i=next(i for i,l in enumerate(rio) if 'Tabela 1. Lista' in l);j=next(j for j in range(i+1,len(rio)) if 'resultados demonstram' in rio[j])
for k,l in enumerate(rio[i:j],i+1):
 if m:=match(l,9):
  a,b=m;add('RioDoce',exact,'Lopes2002','park',re.split(r'\s{2,}',a)[0],int(b[0]),'sampled_stems',f'Table1:textline{k}',ba=num(b[3]),extra='basal area per ha')
mad=get('madre_selva.txt')
# Explicit visible OCR / wrapped-name repairs. No fuzzy species matching.
fix={6619:'Licania octandra',6630:'Inga brachyrhachis',6631:'Protium nodulosum',6632:'Leonia glycycarpa',6633:'Acalypha cuneata',6639:'Endlicheria acuminata',6648:'Cordia collococca',6649:'Miconia impetiolaris',6650:'Licania intrapetiolaris',6651:'Calyptranthes maxima',6658:'Virola calophylla',6659:'Eschweilera coriacea',6660:'Guatteria pilosula',6663:'Triplaris weigeltiana',6669:'Calyptranthes cuspidata',6670:'Macrolobium angustifolium',6672:'Licania longistyla',6681:'Cordia ucayalensis',6686:'Duroia hirsuta',6691:'Quiina rhytidopus',6692:'Psychotria carthagenensis',6695:'Matisia malacocalyx',6696:'Casearia fasciculata',6698:'Inga setosa',6701:'Trichilia poeppigii',6703:'Inga pruriens',6705:'Stylogyne longifolia',6706:'Inga capitata',6725:'Sterculia apetala',6729:'Inga auristellae',6730:'Myrcia dichasialis',6732:'Micropholis guyanensis',6741:'Iryanthera tessmannii',6744:'Tabebuia serratifolia',6753:'Mayna odorata',6758:'Trichilia pallida',6761:'Trichilia pleeana'}
for k,l in enumerate(mad[6613:6763],6614):
 if m:=match(l,7):
  a,b=m;add('Madre_Selva',exact,'MadreSelvaThesis2011','station',a,int(b[0]),'sampled_stems',f'Appendix10:textline{k}',fix.get(k),num(b[1]),'aggregate basal area')
add('Madre_Selva',exact,'MadreSelvaThesis2011','station','Eschweilera itayensis Knuth',2,'sampled_stems','Appendix10:textlines6641–6646',ba=.43725066,extra='wrapped numeric row')
add('Madre_Selva',exact,'MadreSelvaThesis2011','station','lnga stipulacea G. Don',1,'sampled_stems','Appendix10:textlines6748–6750','Inga stipulacea',.00265258,'wrapped numeric row')
# Web representation keeps original page text line numbers, source numeric cells.
def webrows(file,lo,hi):
 lines=[l for l in get(file) if lo<=int(l.split('\t',1)[0])<=hi]
 s='\n'.join(l.split('\t',1)[1] for l in lines)
 for i,r in enumerate(re.findall(r'<tr\b[^>]*>(.*?)</tr>',s,flags=re.S),1):
  cells=[html.unescape(re.sub('<[^>]+>','',x)).strip() for x in re.findall(r'<td\b[^>]*>(.*?)</td>',r,flags=re.S)]
  if cells:yield i,cells
for i,c in webrows('carlos_web.txt',716,1001):
 if len(c)==8 and c[1].isdigit():
  add('Carlos_Botelho',exact,'Nunes2013','0.3ha',c[0],int(c[1]),'sampled_stems',f'Table2.6:row{i}',ba=num(c[2]),extra='aggregate basal area m2; table heading repeats Caetetus but 540/165 and dominant taxa reconcile Carlos Botelho narrative')
for i,c in webrows('salto_web.txt',375,1075):
 if len(c)==9 and c[2].isdigit() and c[0].lower() not in ['total']:
  add('SaltoMorato',exact,'Oliveira2021','1ha_pooled',c[1],int(c[2]),'sampled_stems',f'Table2:row{i}',extra=f'family={c[0]}; elevation presence 50,100,200,300,400m: {",".join(c[4:])}')
par=get('paranapiacaba.txt')
for plot,st,total in [('P1','Tabela 2. Parâmetros',1237),('P2','Tabela 3. Parâmetros',755)]:
 i=next(i for i,l in enumerate(par) if st in l);j=next(j for j in range(i+1,len(par)) if par[j].strip().startswith('Total'))
 rr=[(k,m) for k,l in enumerate(par[i:j],i+1) if (m:=match(l,7))]
 for k,(a,b) in rr:add('Paranapiacaba',near,'Lima2011',plot,a,int(b[0]),'sampled_stems',f'{plot}:textline{k}')
 missing=total-sum(int(b[0]) for k,(a,b) in rr)
 if missing:add('Paranapiacaba',near,'Lima2011',plot,'unresolved table total residual',missing,'sampled_stems',f'{plot}:reported total minus rows')
cap=get('caparu_article.txt');plot=-1
for k,l in enumerate(cap[559:630],560):
 m=re.match(r'^\s*(\d+)\s+(.*?)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+)\s+(\d+\.\d+)\s*$',l)
 if not m:continue
 rank,a,dom,rden,freq,iv=m.groups()
 if rank=='1':plot+=1
 if plot>2:break
 add('Caparu',partial,'CanoStevenson2009',['Colina','Terraza','Igapo'][plot],a,float(rden)*[641,634,514][plot]/100,'approx_stems_from_rounded_density_pct',f'Table3:textline{k}',extra='top 15 only; relative density='+rden)
cat=get('catuaba.txt')
for k,l in enumerate(cat[1244:1288],1245):
 if m:=match(l,7):
  a,b=m;add('Catuaba',partial,'CatuabaThesis','Table9',a,num(b[2]),'stems_per_ha_partial',f'Table9:textline{k}',extra='relative density='+b[3])
 elif k>1250 and 'total de espécies' in l:break
# Parent source exact inventories (retain unknowns in denominator).
st=pd.read_csv(F/'named_tree_stems.csv.gz')
for (f,p,plant),z in st.groupby(['forest','plot','plant'],dropna=False):
 add(f,exact,'PR189_named_tree_stems',str(p),plant,len(z),'sampled_stems',f'parent plot {p}')
mo=pd.read_csv(F/'morro_1990_vertical_stems.csv')
for i,z in mo.iterrows():add(z.forest,exact,'MachadoLonghi1990','stand',z.plant_original,int(z[['lower','middle','upper']].sum()),'sampled_stems',f'Table3:row{i+1}')
d=pd.DataFrame(rows);s=d.groupby(['forest','source','scope','unit']).agg(rows=('weight','size'),weight=('weight','sum')).reset_index()
print(s.to_string(index=False))
for f,n in {'RioDoce':800,'Madre_Selva':376,'Carlos_Botelho':540,'SaltoMorato':668,'Paranapiacaba':1992}.items():
 assert d.loc[d.forest.eq(f),'weight'].sum()==n,(f,d.loc[d.forest.eq(f),'weight'].sum())
assert d.query("forest=='Caparu'").shape[0]==45
d.to_csv(I/'inventory_taxon_rows.csv.gz',index=False,compression={'method':'gzip','mtime':0})
s.to_csv(I/'inventory_source_totals.csv',index=False)
# Compact independent reference snapshots covering every name in every panel.
names=set(d.plant.dropna())
for file in ['gift_plant_traits.csv.gz','fleshy_species_evidence.csv','manu_crop_traits.csv','tallo_species_height.csv','harvard_species_month.csv']:
 a=pd.read_csv(F/file,low_memory=False);a=a[a.plant.isin(names)]
 a.to_csv(I/file,index=False,compression={'method':'gzip','mtime':0} if file.endswith('.gz') else None)
