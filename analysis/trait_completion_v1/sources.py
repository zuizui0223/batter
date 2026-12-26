"""Transcribed source-level candidate means. No outcome data used."""
import pandas as pd
from pathlib import Path
r=[]
def add(key,trait,value,tier,source,context,n='',raw=''):
    r.append([key,trait,value,tier,source,context,n,raw])
def pair(key,p,b,tier,source,context,n='',raw=''):
    add(key,'peak',p,tier,source,context,n,raw)
    add(key,'band',b,tier,source,context,n,raw)
x='https://academic.oup.com/biolinnean/article/137/4/711/6754207'
a=[57.52,19.19,30.85,20.38,58.49,12.90,18.40];b=[55.40,18.61,29.69,19.58,56.52,12.56,17.44]
add('artibeus_fimbriatus','finger',(21*sum(a[:4])+15*sum(b[:4]))/(21*sum(a[4:])+15*sum(b[4:])),'direct',x,'Table 1, ratio of sex-weighted summed means, not individual ratios',36,str(a)+'; '+str(b))
x='https://doi.org/10.1371/journal.pone.0085279'
for k,v in [('molossops_temminckii',11.4),('molossops_neglectus',11.8),('neoplatymops_mattogrossensis',4.3),('molossus_molossus',2.2),('molossus_sinaloae',.2),('molossus_currentium',4.3),('molossus_rufus',1.6),('cynomops_planirostris',7.6),('cynomops_greenhalli',7.8),('promops_nasutus',2),('promops_centralis',2.2),('nyctinomops_macrotis',12),('nyctinomops_laticaudatus',2.4),('tadarida_brasiliensis',3.2),('eumops_nanus',2.8),('eumops_glaucinus',8.4),('eumops_auripendulus',14.3),('eumops_dabbenei',7.6)]:
    # Avoid historically split concepts in primary overlay.
    add(k,'band',v,'context' if k in ['molossus_rufus','eumops_glaucinus','cynomops_greenhalli'] else 'direct',x,'Tables 1-3 low search-call type; published BW' if k not in ['molossus_rufus','eumops_glaucinus','cynomops_greenhalli'] else 'historical concept; excluded from overlay')
x='https://repository.si.edu/server/api/core/bitstreams/0a11945e-7719-476a-bc2c-08e13f78399a/content#page=2'
for k,b,raw in [('myotis_ruber',8,'58-50'),('myotis_yumanensis',52,'median of 89-40 and 94-39'),('myotis_riparius',40,''),('myotis_ciliolabrum',30,''),('myotis_adversus',48,''),('myotis_siligorensis',11,'')]:
    add(k,'band',b,'context',x,'published comparison table; endpoint sweep',raw=raw)
x='https://doi.org/10.3390/d13010018'
for k,p,b in [('pipistrellus_javanicus',50.30,46),('scotophilus_kuhlii',45.64,37.32),('taphozous_melanopogon',33.07,35.91),('myotis_hasseltii',50.06,45.81)]:
    pair(k,p,b,'context',x,'Table 2, mixed tent/free-flight')
x='https://doi.org/10.1007/s13364-020-00503-0'
# Most sampled HME harmonic; start minus end is a sweep proxy, NOT full bandwidth.
for k,p,start,end,n in [
('vampyriscus_brocki',69,83,60,19),('vampyriscus_bidens',101,118,91,16),('mesophylla_macconnelli',101,112,86,9),('sturnira_tildae',65,81,45,49),('artibeus_planirostris',52,65,43,60),('artibeus_obscurus',70,87,57,80),('artibeus_lituratus',65,77,53,99),('artibeus_concolor',95,111,79,90),('carollia_castanea',81,100,69,10),('carollia_perspicillata',69,85,52,50),('rhinophylla_pumilio',67,87,51,49),('chiroderma_trinitatum',97,126,82,20),('ametrida_centurio',100,149,65,50),('uroderma_bilobatum',90,109,78,20),('desmodus_rotundus',61,77,49,40),('hsunycteris_thomasi',99,121,84,20),('choeroniscus_minor',41,61,32,10),('lampronycteris_brachyotis',40,47,33,9),('lophostoma_brasiliense',91,105,79,20),('lophostoma_carrikeri',59,65,46,10),('phylloderma_stenops',64,77,54,30),('gardnerycteris_crenulatum',69,82,60,40),('phyllostomus_discolor',41,47,31,50),('phyllostomus_elongatus',61,68,52,50),('phyllostomus_hastatus',47,54,40,30),('chrotopterus_auritus',91,110,79,40),('glyphonycteris_daviesi',60,65,50,10),('micronycteris_hirsuta',52,63,48,25),('trachops_cirrhosus',61,84,46,49)]:
    pair(k,p,start-end,'context',x,'Table 1 post-release; modal sampled HME; endpoint sweep proxy',n,f'{start}-{end}')
x='https://qeios-uploads.s3.eu-west-1.amazonaws.com/publication-ancillary-files/13OC3I/supplementary-material-1.pdf'
for k,p,b in [('diclidurus_ingens',18.50,1.11),('peropteryx_kappleri',30.80,1.27),('saccopteryx_leptura',49.90,2.58),('cormura_brevirostris',24.13,1.62)]:
    pair(k,p,b,'context',x,'supplement, sonotype; low call if alternating; unlinked to individual')
# Existing raw EuroBaTrait means, matched by species/source/n/note. Endpoint width.
add('myotis_crypticus','band',24.37,'context','https://doi.org/10.6084/m9.figshare.21777161','Vigie-Chiro, matched mean max-min, France/Spain',2045)
add('plecotus_kolombatovici','band',11.82,'context','https://doi.org/10.6084/m9.figshare.21777161','Vigie-Chiro, matched mean max-min, Croatia/Turkey',76)
pd.DataFrame(r,columns=['key','trait','value','tier','source','context','n','raw']).to_csv(Path(__file__).with_name('source_values.csv'),index=False)
