"""Source admission audit; not a bat-height regression. Usage: python audit.py original.zip"""
import hashlib, io, json, re, sys, zipfile
from pathlib import Path
import openpyxl
p=Path(sys.argv[1]); raw=p.read_bytes()
with zipfile.ZipFile(io.BytesIO(raw)) as z:
    assert z.testzip() is None
    workbook=z.read('Paixaoetal2023_Drayad.xlsx')
    readme=z.read('README.md')
w=openpyxl.load_workbook(io.BytesIO(workbook),data_only=True)
assert w.sheetnames==['Acronyms','Fruiting phenology','Sample effort','Interaction matrix','glmm']
read=lambda sheet:list(w[sheet].values)
classmap={r[0]:r[3].lower()[:-1] for r in read('Acronyms')[19:42]}
mapsp={'C_j':'cereus','X_g':'xiquexique','P_p':'pilosocereus','M_z':'melocactus'}
m=read('Interaction matrix'); cols=list(m[0][1:]); assert len(cols)==23 and set(cols)==set(classmap)
classes=['bird','mammal','reptile']; matrix={}; bat={}; mammals={}
for row in m[1:5]:
    sp=mapsp[row[0]]; counts=dict(zip(cols,row[1:])); assert all(isinstance(v,int) and v>=0 for v in counts.values())
    matrix[sp]={c:sum(v for k,v in counts.items() if classmap[k]==c) for c in classes}
    bat[sp]=counts['Bat']; mammals[sp]={k:v for k,v in counts.items() if classmap[k]=='mammal' and v>0}
rows=[]
for idx,(sp,h,k,n) in enumerate(read('glmm')[1:],2):
    assert sp in matrix and k in classes and float(h)>=0 and isinstance(n,int) and n>=0
    rows.append(dict(row=idx,plant=sp,height=float(h),animal_class=k,n=n))
assert len(rows)==105
blocks=[]
for i in range(0,len(rows),3):
    g=rows[i:i+3]; assert len(set(r['plant'] for r in g))==1 and [r['animal_class'] for r in g]==classes
    if len(set(r['height'] for r in g))>1:blocks.append(g)
glmm={sp:{c:sum(r['n'] for r in rows if r['plant']==sp and r['animal_class']==c) for c in classes} for sp in matrix}
diff={sp:{c:glmm[sp][c]-matrix[sp][c] for c in classes} for sp in matrix}
assert sum(sum(v.values()) for v in matrix.values())==sum(sum(v.values()) for v in glmm.values())==203
assert sum(bat.values())==1 and bat['pilosocereus']==1
pilo=[r for r in rows if r['plant']=='pilosocereus' and r['animal_class']=='mammal' and r['n']>0]
assert len(pilo)==2 and all(r['n']==1 for r in pilo) and mammals['pilosocereus']=={'Cal_jac':1,'Bat':1}
assignments=[{'bat_height_m':pilo[i]['height'],'marmoset_height_m':pilo[1-i]['height']} for i in range(2)]
effort={r[0]:int(re.match(r'(\d+) \(\d+\)',r[1])[1]) for r in read('Sample effort')[1:6]}
assert sum(effort.values())==2929
phen=read('Fruiting phenology'); adults={r[0]:r[1] for r in phen[2:7]}; assert len(adults)==5
receipt={'source_doi':'10.5061/dryad.k98sf7mc7','archive_sha256':hashlib.sha256(raw).hexdigest(),'workbook_sha256':hashlib.sha256(workbook).hexdigest(),'crc_pass':True,'sheets':w.sheetnames,'matrix_plant_count':4,'matrix_animal_labels':23,'matrix_events':203,'glmm_rows':len(rows),'glmm_events':203,'matrix_class_counts':matrix,'glmm_class_counts':glmm,'glmm_minus_matrix':diff,'bat_counts':bat,'pilosocereus_positive_mammal_labels':mammals['pilosocereus'],'pilosocereus_positive_mammal_height_rows':pilo,'conditional_assignments':assignments,'conditional_not_identified':True,'triplets_with_height_disagreement':blocks,'effort_camera_days':effort,'total_effort':sum(effort.values()),'phenology_adult_counts':adults,'phenology_month_headers_literal':[str(x) for x in phen[1][2:]],'status':'BAT_HEIGHT_INSUFFICIENT_SUPPORT_NO_MODEL','reason':'One unidentified nectarivorous bat event. No event/camera IDs, dates or height-specific effort/availability in distributed tables. Marginal count agreement does not establish event-level matching. No exact bat height assigned.'}
print(json.dumps(receipt,ensure_ascii=False,indent=2))
