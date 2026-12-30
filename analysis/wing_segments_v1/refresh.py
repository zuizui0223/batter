# Optional rebuild. Requires parent trait_niche_evolution_v1 inputs, panel and trees.
import urllib.request,subprocess,numpy as np,pandas as pd,rdata,runpy
url='https://raw.githubusercontent.com/aorkney/Bats_n_Birds/main/'
for f,u in dict(hand=url+'handwing_array_nov_08_2023.RData',meta=url+'Bat_CT_process_list_Andrew_only_upload_copy.csv',doc='https://pmc-oa-opendata.s3.amazonaws.com/PMC13048274.1/obag007_supplemental_file.docx',tv='https://raw.githubusercontent.com/zuizui0223/batter/372e8a3df71259733ca0628c3a054c0867d2ecba/database/tables/trait_values.csv.gz').items():
 urllib.request.urlretrieve(u,f)
subprocess.run(['sha256sum','-c','sources.sha256'],check=True)
a=rdata.read_rda('hand')['handwing.array']
assert a.shape==(18,2,111) and np.allclose(a[:,0,:],0)
np.save('a.npy',a.values);np.savetxt('names',a.dim_2.values,fmt='%s')
p='../trait_niche_evolution_v1/'
pd.read_csv(p+'inputs/traits.csv.gz')[['accepted_key','forearm_mm']].to_csv('fa.csv',index=False)
runpy.run_path('build.py')
t=np.load(p+'trees.npz');i=np.isin(t['keys'],pd.read_csv('linked.csv').key)
np.savez_compressed('subset.npz',keys=t['keys'][i],C=t['C'][:,i][:,:,i])
