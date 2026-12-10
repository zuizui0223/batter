import zipfile, pathlib, hashlib, xml.etree.ElementTree as ET, collections, statistics, json, math
p=pathlib.Path('recovered/Raw data for bite force.xlsx')
assert hashlib.sha256(p.read_bytes()).hexdigest()=='70bebf94e5343ae9efbc046830c0827b468304e0a7a9519565877900fea543c4'
ns={'x':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    ss=[''.join(t.text or '' for t in si.findall('.//x:t',ns)) for si in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('x:si',ns)] if 'xl/sharedStrings.xml' in z.namelist() else []
    wb=ET.fromstring(z.read('xl/workbook.xml'));rel={v.attrib['Id']:v.attrib['Target'] for v in ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))}
    sheets=[x for x in wb.findall('x:sheets/x:sheet',ns) if x.attrib['name']=='Sheet1'];assert len(sheets)==1
    target=rel[sheets[0].attrib['{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id']]
    path=target.lstrip('/') if target.startswith('/') else 'xl/'+target
    rows=[]
    for row in ET.fromstring(z.read(path)).findall('.//x:sheetData/x:row',ns):
        cells={}
        for c in row.findall('x:c',ns):
            v=c.find('x:v',ns)
            if v is None and c.attrib.get('t')!='inlineStr':continue
            a=''.join(t.text or '' for t in c.findall('.//x:t',ns)) if c.attrib.get('t')=='inlineStr' else ss[int(v.text)] if c.attrib.get('t')=='s' else v.text
            cells[''.join(v for v in c.attrib['r'] if v.isalpha())]=a
        rows.append(cells)
assert [rows[0][x] for x in ['B','C','F','H','I']]==['Band No.','Species Name','Age','FA','Weight']
expected={'Kein':('Kerivoula intermedia',71,3.16,.52,28.69,1.74),'Kepa':('Kerivoula papillosa',41,9.05,1.23,41.64,1.99),'Mucy':('Murina cyclotis',11,8.45,.51,35.85,1.29),'Musu':('Murina suilla',29,3.99,.45,30.29,2.11),'Phat':('Phoniscus atrox',15,4.87,.48,33.31,1.08)}
def f(x):
    try:
        a=float(x)
        return a if math.isfinite(a) and a>0 else None
    except (ValueError,TypeError):return None
def describe(x):
    return {'n':len(x),'mean':statistics.mean(x),'sd':statistics.stdev(x) if len(x)>1 else None,'min':min(x),'max':max(x)}
out={}; raw={}
for code,(name,n,m,ms,fa,fs) in expected.items():
    rr=[r for r in rows[1:] if r.get('C','').strip()==code]
    records=[];excluded=[];seen=collections.Counter()
    for r in rr:
        band=r.get('B','').strip(); age=r.get('F',''); w=f(r.get('I')); a=f(r.get('H'))
        if band:seen[band]+=1
        if age!='A' or not band or w is None or a is None:
            excluded.append({'band':band,'age':age,'valid_weight':w is not None,'valid_fa':a is not None});continue
        records.append({'band':band,'mass_g':w,'forearm_mm':a,'sex':r.get('E','')})
    dup={k:v for k,v in seen.items() if v>1}
    assert records
    unique=[r for r in records if r['band'] not in dup]
    assert unique
    w=describe([r['mass_g'] for r in records]);a=describe([r['forearm_mm'] for r in records]);raw[code]=unique
    out[name]={'code':code,'source_rows':len(rr),'unique_bands':len(seen),'excluded':excluded,'duplicate_ids':dup,'duplicate_records':[r for r in records if r['band'] in dup],'mass_g':w,'forearm_mm':a,'unique_id_sensitivity':{'mass_g':describe([r['mass_g'] for r in unique]),'forearm_mm':describe([r['forearm_mm'] for r in unique])},'published':{'n':n,'mass_mean':m,'mass_sd':ms,'forearm_mean':fa,'forearm_sd':fs},'printed_differences':{'mass_mean':w['mean']-m,'mass_sd':w['sd']-ms,'forearm_mean':a['mean']-fa,'forearm_sd':a['sd']-fs},'sex_counts':dict(collections.Counter(r['sex'] for r in records))}
def probability(xs,ys):
    return sum((x>y)+.5*(x==y) for x in xs for y in ys)/(len(xs)*len(ys))
contrast={}
for k in ['mass_g','forearm_mm']:
    a=[r[k] for r in raw['Kepa']];b=[r[k] for r in raw['Mucy']];contrast[k]={'relative_mean_pct':100*(statistics.mean(a)/statistics.mean(b)-1),'mean_difference':statistics.mean(a)-statistics.mean(b),'pairwise_Kepa_greater_or_half_tie':probability(a,b),'overlap_range':[max(min(a),min(b)),min(max(a),max(b))]}
result={'source':'10.5061/dryad.q2n24 version 8401, original workbook','worksheet_rows':len(rows),'species':out,'contrast':contrast,'note':'Cross-cohort species descriptive comparison only. No wing area, wing loading or flight performance measured.'}
pathlib.Path('MORPHOLOGY_RESULT.json').write_text(json.dumps(result,indent=2,sort_keys=True))
print('RESULT_JSON',json.dumps(result,sort_keys=True))
