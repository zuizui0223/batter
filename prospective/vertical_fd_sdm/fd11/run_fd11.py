"""FD11 prey-side source diagnostics; not bat height prediction. Python3 + numpy/pandas, pdftotext."""
import subprocess,xml.etree.ElementTree as E,re,pathlib,csv,json,zipfile,hashlib,io,sys,itertools
import numpy as np
import pandas as pd
P=pathlib.Path(__file__).resolve().parent; O=P/'results';O.mkdir(exist_ok=True)
I=pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else P.parent
sha=lambda b:hashlib.sha256(b).hexdigest()
p=I/'fd11-source-intake.zip';assert sha(p.read_bytes())=='46f5d40482fe906b1755c9f41aa8136f4fc8b273f3ca5161a8e1a34ccecf20ed'
z=zipfile.ZipFile(p);assert z.testzip() is None;rec=json.loads(z.read('receipt.json')); assert len(rec['records'])==6
R=P/'source'/'raw';R.mkdir(parents=True,exist_ok=True)
for item in rec['records']:
 b=z.read('raw/'+item['file']);assert sha(b)==item['sha256'];assert hashlib.md5(b).hexdigest()==item['md5'];(R/item['file']).write_bytes(b)
checks=0
# Extract by right edges of aligned integer columns; preserve original printed totals separately.
def readpdf(n,ends,first):
 global checks
 xml=subprocess.check_output(['pdftotext','-bbox-layout',str(R/f'amorim__41598_2022_5677_MOESM{n}_ESM.pdf'),'-'])
 ws=[(float(w.attrib['xMin']),float(w.attrib['xMax']),float(w.attrib['yMin']),w.text) for w in E.fromstring(xml).iter() if w.tag.endswith('word')]
 y0=next(w[2] for w in ws if w[3]==first);y1=next(w[2] for w in ws if w[3]=='TOTAL' and w[2]>y0)
 starts=sorted(w[2] for w in ws if w[0]<32 and y0-.1<=w[2]<=y1+.1);out=[]
 for y in starts:
  row=[w for w in ws if abs(w[2]-y)<.65];name=' '.join(w[3] for w in sorted(row) if w[1]<ends[0]-27);a=[]
  for x in ends:
   w=[w for w in row if abs(w[1]-x)<2 and re.fullmatch(r'\d+',w[3] or '')];assert len(w)<=1;a.append(int(w[0][3]) if w else 0)
  out.append([name]+a)
 d=pd.DataFrame(out,columns=['taxon','m0','m8','m16','m24','m32','printed_total']).set_index('taxon');d['cell_total']=d.iloc[:,:5].sum(axis=1);d['row_difference']=d.cell_total-d.printed_total;checks+=len(d)*6
 return d
A=readpdf(2,[130.2,162.5,194.8,227,259.3,291],'Diptera');F=readpdf(3,[137.4,165.6,193.8,222,250.2,284.9],'Phoridae');H=list(A.columns[:5]);assert A.shape[0]==19 and F.shape[0]==57
assert list(A.loc['TOTAL',H])==[11689,7220,5485,9154,4230];assert list(F.loc['TOTAL',H])==list(A.loc['Diptera',H]);assert (F.drop('TOTAL')[H].sum()==F.loc['TOTAL',H]).all()
assert A.drop('TOTAL').cell_total.sum()==38131 and A.loc['TOTAL','printed_total']==37778
assert A.row_difference.eq(0).all();assert F.loc[F.row_difference!=0,'row_difference'].to_dict()=={'Phoridae':-52,'Empididae':-7}
A.to_csv(O/'amorim_order_counts.csv');F.to_csv(O/'amorim_diptera_family_counts.csv')
def tv(x,y):return float(abs(x-y).sum()/2)
def js(x,y):
 m=(x+y)/2
 def kl(a):return sum(v*np.log(v/w) for v,w in zip(a,m) if v>0)
 return float((kl(x)+kl(y))/2)
def prof(a):
 a=np.asarray(a,dtype=float);return a/a.sum()
D=prof(A.loc['Diptera',H]);L=prof(A.loc['Lepidoptera',H]);contrast={'diptera_counts':A.loc['Diptera',H].tolist(),'lepidoptera_counts':A.loc['Lepidoptera',H].tolist(),'diptera_profile':D.tolist(),'lepidoptera_profile':L.tolist(),'tv':tv(D,L),'js_nats':js(D,L),'upper16_difference':float(L[2:].sum()-D[2:].sum()),'upper24_difference':float(L[3:].sum()-D[3:].sum()),'upper16_diptera':float(D[2:].sum()),'upper16_lepidoptera':float(L[2:].sum()),'upper24_diptera':float(D[3:].sum()),'upper24_lepidoptera':float(L[3:].sum())}
fr=F.drop('TOTAL').copy();fp=fr[H].div(fr.cell_total,axis=0);fr['upper16']=fp.iloc[:,2:].sum(1);fr['upper24']=fp.iloc[:,3:].sum(1);fr['tv_order']=abs(fp-D).sum(1)/2;fr['delta_upper16']=fr.upper16-D[2:].sum();fr['delta_upper24']=fr.upper24-D[3:].sum();fr.to_csv(O/'family_profile_diagnostics.csv')
summ=[]
for cutoff in [20,50,100]:
 for setting in ['consistent_only','all_height_cells']:
  a=fr[fr.cell_total.ge(cutoff)&(fr.row_difference.eq(0) if setting=='consistent_only' else True)]; w=a.cell_total/a.cell_total.sum();d={"cutoff":cutoff,"setting":setting,"families":len(a),"counts":int(a.cell_total.sum()),"coverage_of_Diptera":float(a.cell_total.sum()/16600),"weighted_TV":float(w@a.tv_order),"weighted_abs_upper16_error":float(w@abs(a.delta_upper16)),"weighted_abs_upper24_error":float(w@abs(a.delta_upper24)),"min_upper16":float(a.upper16.min()),"max_upper16":float(a.upper16.max()),"min_family":a.upper16.idxmin(),"max_family":a.upper16.idxmax(),"above_order_upper16":int((a.upper16>D[2:].sum()).sum()),"more_upper_than_Lepidoptera16":int((a.upper16>L[2:].sum()).sum()),"above_order_upper24":int((a.upper24>D[3:].sum()).sum())};summ.append(d)
pd.DataFrame(summ).to_csv(O/'family_resolution_summary.csv',index=False)
# Basset: margins, not joint design. No rate or independent repeated comparisons.
B=pd.read_csv(R/'basset__Dryad2015.txt',sep='\t',encoding='latin1',keep_default_na=False);assert B.TaxaCode.is_unique and len(B)==5858
site=['B1','B2','C1','C2','C3','F1','F2','F3','I1','R1','R2','R3'];hab=['Litter','Understory','Canopy','UpperCanopy'];sur=[f'Survey{x}' for x in range(1,5)]; cols=site+hab+sur
blank=int(B[cols].eq('').sum().sum());N=B[cols].replace('',0).apply(pd.to_numeric,errors='raise');assert (N>=0).all().all() and (N==N.astype(int)).all().all()
marg=pd.DataFrame({'site':N[site].sum(1),'strata':N[hab].sum(1),'survey':N[sur].sum(1)});ok=marg.nunique(axis=1).eq(1);B2=pd.concat([B[['TaxaCode','Order','Family']],N[hab]],axis=1);bs=B2.groupby('Order')[hab].sum();bs['total']=bs.sum(1);bs['above_litter_total']=bs[hab[1:]].sum(1);bs['canopy_fraction']=bs[['Canopy','UpperCanopy']].sum(1)/bs.total;bs['canopy_fraction_exclude_litter']=bs[['Canopy','UpperCanopy']].sum(1)/bs.above_litter_total.replace(0,np.nan);bs.to_csv(O/'basset_order_margins.csv');
# independently verify order sums and row marginal counts.
for k in hab:assert bs[k].sum()==N[k].sum();checks+=1
basset={'taxa':len(B),'orders':int(B.Order.nunique()),'blank_count_fields':blank,'marginal_equal_rows':int(ok.sum()),'marginal_mismatch_rows':int((~ok).sum()),'totals':{k:int(v) for k,v in marg.sum().items()},'order_focal':bs.loc[['Diptera','Lepidoptera']].to_dict('index'),'joint_season_height':False,'effort_by_protocol_height':False}
# Diet evidence as categorical report census, not preference weights. Exact taxon names.
T=pd.read_csv(R/'eurobatrait__08_diet.csv',keep_default_na=False);T['name']=T.verbatimScientificName.str.lower().str.strip();Z=zipfile.ZipFile(I/'bat_vertical_fd_FD2.zip');assert Z.testzip() is None;assert sha((I/'bat_vertical_fd_FD2.zip').read_bytes())=='82287ee0eebc3529c75611a3313ce35b75e0be57dee29fabf7cf21e85516d7d8';n=np.load(io.BytesIO(Z.read('results/relative_profiles_and_fd.npz')),allow_pickle=False);names=set(n['species']);
Z2=zipfile.ZipFile(I/'global-acoustic-traits-329.zip');assert Z2.testzip() is None;assert sha((I/'global-acoustic-traits-329.zip').read_bytes())=='81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4';t=pd.read_csv(Z2.open('candidate_table.csv'));an=set(t.Species.str.strip().str.lower().str.replace(r'\s+','_',regex=True)); assert len(an)==329
first=T[T.verbatimTraitName.eq('FirstMainPreyItem')];keys=['name','ShortReference','Area','verbatimTraitMethod','verbatimTraitValue'];unique=first[keys].drop_duplicates();emp=unique[~unique.ShortReference.isin(['Experts','Unpublished data'])&~unique.verbatimTraitMethod.eq('NA')];
rows=[]
for name,g in T.groupby('name'):
 e=emp[emp.name.eq(name)];f=unique[unique.name.eq(name)];rows.append({'species':name,'fd2':name in names,'fd10_common':name in names&an,'first_reports':len(f),'published_method_first_reports':len(e),'distinct_first_prey_all':f.verbatimTraitValue.nunique(),'distinct_first_prey_published_method':e.verbatimTraitValue.nunique(),'published_method_labels':'|'.join(sorted(set(e.verbatimTraitValue)))})
diet=pd.DataFrame(rows);diet.to_csv(O/'diet_support.csv',index=False)
dietsummary={'rows':len(T),'taxa':len(diet),'first_rows':len(first),'unique_first_records':len(unique),'published_method_first_records':len(emp),'first_taxa':int(diet.first_reports.gt(0).sum()),'published_method_first_taxa':int(diet.published_method_first_reports.gt(0).sum()),'published_method_first_disagreement':int(diet.distinct_first_prey_published_method.gt(1).sum()),'fd2_exact_taxa':int(diet.fd2.sum()),'fd2_first_taxa':int((diet.fd2&diet.first_reports.gt(0)).sum()),'fd2_published_method_first_taxa':int((diet.fd2&diet.published_method_first_reports.gt(0)).sum()),'fd10_exact_taxa':int(diet.fd10_common.sum()),'fd10_published_method_first_taxa':int((diet.fd10_common&diet.published_method_first_reports.gt(0)).sum())}
# Independent TV and row sums (pairwise positive differences, cumulative numerator counts).
assert abs(contrast['tv']-sum(max(x-y,0) for x,y in zip(D,L)))<1e-12;checks+=1
for _,a in fr.iterrows():
 assert abs(a.upper16-(a.m16+a.m24+a.m32)/a.cell_total)<1e-12;assert abs(a.upper24-(a.m24+a.m32)/a.cell_total)<1e-12;checks+=2
for row in summ:
 a=fr[fr.cell_total.ge(row['cutoff'])&(fr.row_difference.eq(0) if row['setting']=='consistent_only' else True)];assert abs(row['weighted_TV']-sum(abs(a[k]-a.cell_total*D[j]).sum() for j,k in enumerate(H))/(2*a.cell_total.sum()))<1e-12;checks+=1
res={'status':'PREY_PROFILE_DIAGNOSTIC_ONLY_NO_BAT_CALIBRATION','source_zip_sha256':sha(p.read_bytes()),'source_files_verified':6,'S1_printed_total':37778,'S1_row_sum':38131,'S1_column_difference':(A.drop('TOTAL')[H].sum()-A.loc['TOTAL',H]).tolist(),'S2_printed_inconsistent':F.loc[F.row_difference!=0,['printed_total','cell_total','row_difference']].to_dict('index'),'S2_height_total':16600,'order_contrast':contrast,'family_summaries':summ,'basset':basset,'diet':dietsummary,'arithmetic_checks':checks,'limits':['single tower and printed inconsistencies; no across-forest/season inference','Basset margins, different sampling protocols and no effort join','diet ranks not consumption fractions or preferences','no new paired prey-bat validation']}
(O/'receipt.json').write_text(json.dumps(res,indent=2,ensure_ascii=False)+'\n');print(json.dumps(res,indent=2))
