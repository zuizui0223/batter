import re,zipfile,xml.etree.ElementTree as ET
s=zipfile.ZipFile('doc').read('word/document.xml').decode()
r=ET.fromstring(s)
pre=' '.join(''.join(p.itertext()) for p in r.findall('.//{*}body/{*}p'))
rows=[[''.join(c.itertext()).strip() for c in tr.findall('{*}tc')] for tr in r.find('.//{*}tbl').findall('{*}tr')]
import pandas as pd,numpy as np
d=pd.read_csv('meta',encoding='cp1252');a=np.load('a.npy')[:,1,:].T;names=open('names').read().split()
t=pd.read_csv('tv',compression='gzip',low_memory=False);t=t[t.source.str.contains('Orkney',na=False)]
d['key']=d.Name.map(t.set_index('specimen').accepted_key.to_dict())
d['ratio']=a[:,11]/a[:,17];d['chk']=d.Name.map(t[t.trait=='digit3_over_digit5'].set_index('specimen').value.to_dict())
d['flag']=d.Name.map(t.set_index('specimen').note.to_dict())
d['name']=names
d['d3']=a[:,11];d['d5']=a[:,17]
assert np.allclose(d.ratio,d.chk) and len(d)==111
cols='MC3 PP3 PD3 MC5 PP5 PD5'.split()
d['P2_3']=a[:,10]-a[:,9];d['terminal3_increment']=a[:,11]-a[:,10]
d[cols]=np.c_[a[:,8],a[:,9]-a[:,8],a[:,11]-a[:,9],a[:,15],a[:,16]-a[:,15],a[:,17]-a[:,16]]
assert np.allclose(d[cols[:3]].sum(axis=1),d.d3) and np.allclose(d[cols[3:]].sum(axis=1),d.d5)
d[['Name','MorphoSource','Lifestage','name','key','flag','d3','d5','P2_3','terminal3_increment']+cols].to_csv('ct.csv',index=False)
p='../trait_niche_evolution_v1/'
panel=pd.read_csv(p+'panel.csv',index_col=0)
fa=pd.read_csv('fa.csv',index_col=0).forearm_mm
c=d[d.flag.eq('eligible_adult_exact')].set_index('key')[cols].copy()
c['FA']=fa;c['source']='CT'
lookup={k:v.lower().replace(' ','_') for k,v in re.findall(r'([A-Z][a-z]{5})\s*=\s*([A-Z][a-z]+ [a-z]+)',pre)}
mx=[]
for row in rows[2:]:
 if len(row)<12:continue
 code=row[0][:6];tag={'Beaall':'Baeall','Censex':'Censen','Encart':'Enchar'}.get(code,code)
 key=lookup[tag]
 key={'chirederma_scopaeum':'chiroderma_scopaeum','enchistenes_hartii':'enchisthenes_hartii'}.get(key,key)
 mx.append([key,code,int(row[0].split('=')[1])]+[float(re.match(r'-?\d+\.\d+',s)[0]) for s in row[1:12]])
m=pd.DataFrame(mx,columns=['key','code','n']+rows[0][1:12]).set_index('key')
print(len(m),m.n.sum(),m.index.difference(panel.index).tolist())
m.to_csv('mexico_log.csv')
b=np.exp(m[cols].add(m.FA,axis=0));b['FA']=np.exp(m.FA);b['source']='MX'
print(b.loc[b.index.intersection(c.index),cols].round(2));print(c.loc[b.index.intersection(c.index),cols].round(2))
raw=pd.concat([c,b]);raw.to_csv('lengths.csv')
z=raw.join(panel[['family','mass','voice_low','aspect','loading','capture','acoustic','above']],how='inner')
print(z.groupby('source').count().T);print(z[z.capture.notna()][['source','FA','voice_low','capture']].round(2).to_string())
z.to_csv('linked.csv')
