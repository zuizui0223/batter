"""Extract verified public source records. Run with path to raw downloaded files."""
from pathlib import Path
import sys,json,hashlib,re
import numpy as np,pandas as pd
from scipy.io import loadmat
from lxml import html
P=Path(__file__).resolve().parent;R=Path(sys.argv[1]);I=P/'inputs'
def key(s):return str(s).strip().lower().replace(' ','_')
aliases={'glyphonycteris_daviesis':'glyphonycteris_daviesi','lampronycteris_brachiotis':'lampronycteris_brachyotis','lophostoma_brasiliensis':'lophostoma_brasiliense','macrophylum_macrophylum':'macrophyllum_macrophyllum','mimon_crenulatum':'gardnerycteris_crenulatum'}
rows=[];receipts=[]
def receipt(name,url):
 b=(R/name).read_bytes();receipts.append(dict(file=name,url=url,bytes=len(b),sha256=hashlib.sha256(b).hexdigest()))
for p in sorted(R.glob('*overall_lin_threshold.mat')):
 d=loadmat(p);s=str(d['species'][0]);k=aliases.get(key(s),key(s));n=int(d['indnum'][0,0]);a=d['thresholds'];assert a.shape[1]==n+4
 for freq,*vals in a:
  for i in range(n):
   rows.append(dict(bat_key=k,original_species=s,individual_id=str(d['individuals'][0,i+1][0]),freq_khz=freq,abr_threshold_db=vals[i]))
 receipt(p.name,'https://zenodo.org/records/4672839/files/'+p.name)
pd.DataFrame(rows).to_csv(I/'abr_individual_frequency.csv',index=False)
p='EO_Call_Parameter_mean_all_ind.xlsx';d=pd.read_excel(R/p,sheet_name='All_calls_parameter').dropna(subset=['species','peak freq(max)']);d=d.assign(bat_key=d.species.map(key),peak_khz=d['peak freq(max)']/1000,duration_ms=d.duration*1000,bandwidth_khz=d['bandw(max)']/1000,n_ind=d['# ind'],n_calls=d.calls)
d[['bat_key','species','peak_khz','duration_ms','bandwidth_khz','n_ind','n_calls']].to_csv(I/'measured_calls.csv',index=False);receipt(p,'https://zenodo.org/records/4672839/files/'+p)
receipt('ABR_Data_Explanation.txt','https://zenodo.org/records/4672839/files/ABR_Data_Explanation.txt')
a=html.fromstring((R/'accel_html').read_text())
def cells(tr):return [x.text_content().strip() for x in tr.xpath('./th|./td')]
n={key(c[0].split(' (')[0].split(' ')[0]+' '+c[0].split(' ')[1]):tuple(map(int,re.findall(r'\d+',c[1])))+(int(re.findall(r'\d+',c[2])[0]),) for tr in a.xpath('//table')[1].xpath('.//tr') if len(c:=cells(tr))==3 and c[1].startswith('N =') and c[0]!='TOTAL'}
res=[]
for tr in a.xpath('//table')[2].xpath('.//tr'):
 c=cells(tr)
 if len(c)!=7 or c[0]=='Taxa':continue
 name=key(c[0]);z=dict(bat_key=name,source_species=c[0]);z.update(n_flight=n[name][0],n_runs=n[name][1],n_morph=n[name][2])
 for v,s in zip(['ifa','mass_g','span_cm','relative_wl','ar','tip_index'],c[1:]):
  x=list(map(lambda x: float(x.strip().replace(',','.')),s.split('±')));z[v]=x[0];z[v+'_sd']=x[1] if len(x)>1 else np.nan
 z['derived_wl']=z['mass_g']*.001*9.81*z['ar']/(z['span_cm']*.01)**2
 res.append(z)
pd.DataFrame(res).to_csv(I/'flight_acceleration_species.csv',index=False)
receipt('accel_html','https://doi.org/10.11606/1807-0205/2025.65.006 (Tables 2–3, exact HTML)')
m=[]
for sn,col in [('Bat-Intact A. luna','body capture'),('Bat-Ablated A. luna','capture'),('Bat-A. polyphemus','capture'),('Bat-G. mellonella','capture')]:
 d=pd.read_excel(R/'moth_trials',sheet_name=sn)
 d=d[d[col].isin([0,1]) & d.bat.notna()]
 for _,r in d.iterrows():m.append(dict(treatment=sn,date=r.date,bat_id=r.bat,capture=int(r[col]),source_row=int(r.name)+2))
pd.DataFrame(m).to_csv(I/'moth_capture_trials.csv',index=False);receipt('moth_trials','https://doi.org/10.5061/dryad.0vn84 (Zenodo 4937405)')
pd.DataFrame(receipts).to_csv(I/'public_receipts.csv',index=False)
print('ABR/calls/flight/trials',len(rows),len(pd.read_csv(I/'measured_calls.csv')),len(res),len(m))
