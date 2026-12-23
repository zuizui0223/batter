"""Extract published site metadata and pooled-layer weighted species activity.
No vertical counts inferred. Table 5 row identities checked against Table 3.
"""
import fitz,csv,pathlib,sys,re,hashlib
p=pathlib.Path(sys.argv[1])
assert hashlib.sha256(p.read_bytes()).hexdigest()=='50ed08a9ac854e184aa5002226945143f7682d3ab1efb44ef2e16d4a2e6964a0'
d=fitz.open(p);out=pathlib.Path(__file__).parent
def table(i):return d[i].find_tables().tables[0].extract()
def num(s):return float(s.replace('\n','').replace(',','.').replace('%',''))
meta=[r for r in table(9) if r[0] in ('19','23','87')]
raw=[r for i in [11,12] for r in table(i) if r[0] in ('19','23','87')]
assert len(meta)==len(raw)==44
idx=list(range(3,22))+[22]+list(range(25,30))
taxa=['Barbastella barbastellus','Eptesicus serotinus','Hypsugo savii','Myotis alcathoe','Myotis bechsteinii','Myotis brandtii','Myotis daubentonii','Myotis emarginatus','Myotis myotis','Myotis mystacinus','Myotis nattereri','Miniopterus schreibersii','Nyctalus lasiopterus','Nyctalus leisleri','Nyctalus noctula','Plecotus auritus','Plecotus austriacus','Pipistrellus kuhlii','Pipistrellus nathusii','Pipistrellus pipistrellus','Pipistrellus pygmaeus','Rhinolophus euryale','Rhinolophus ferrumequinum','Rhinolophus hipposideros','Vespertilio murinus']
assert len(idx)==len(taxa)==25
mout=[];vout=[]
for j,(a,b) in enumerate(zip(meta,raw),1):
 if b[2]=='Les Tartasses':
  assert b[30]=='' and b[12]=='138,3\n3';b[30]='7' # printed richness appears on adjacent extracted row
 assert a[0]==b[0] and a[7]==b[30],(j,a,b)
 if a[2]!=b[2]: print('name variants',j,a[2],b[2])
 site=f'limousin_{j:02d}'
 mout.append([site,*a[:3],b[1],b[2],int(a[3]),int(a[4]),num(a[5]),num(a[6]),int(a[7]),num(a[8])])
 vals=[num(b[i]) if b[i] not in ('',None) else None for i in idx]
 assert sum(v is not None and v>0 for v in vals)==int(a[7]),(j,a,vals)
 for sp,v in zip(taxa,vals):vout.append([site,sp,v,'printed_blank_not_detected' if v is None else 'printed_weighted_rate'])
# Cross-check all printed site and species margins.
assert sum(x[6] for x in mout)==242
assert sum(x[7] for x in mout)==7922
published=[37,40,1,24,25,18,12,13,35,22,26,1,13,13,7,30,9,35,5,44,4,1,3,19,4]
actual=[sum(r[1]==sp and r[2] is not None and r[2]>0 for r in vout) for sp in taxa]
assert actual==published,(actual,published)
for name,header,rs in [('limousin_sites.csv',['site_id','department','commune_table3','site_table3','commune_table5','site_table5','stations_both_layers','five_min_bins','weighted_contacts','weighted_contacts_hour','richness','richness_pct'],mout),('limousin_horizontal.csv',['site_id','taxon','weighted_contacts_hour','value_status'],vout)]:
 with (out/name).open('w',newline='') as f: w=csv.writer(f);w.writerow(header);w.writerows(rs)
print('44 sites, 1100 cells, row richness and 25 taxon site margins verified')
