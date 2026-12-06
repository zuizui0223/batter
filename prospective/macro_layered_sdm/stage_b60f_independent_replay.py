#!/usr/bin/env python3
"""Independent scalar audit of B60F's saved-result synthesis (no main import).

Usage: python stage_b60f_independent_replay.py C.zip D.zip E.zip B60F_DIR AUDIT.json
This program re-aggregates archived group CSV values and validates all exported
numeric tables. It does not rescore species forecasts or fit models.
"""
from __future__ import annotations
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import sys
import zipfile
import xml.etree.ElementTree as ET

SPECS = {
    'B60C': ('6cb8b7112178e73ad31714d8f04c7ca64d0a1a87483fa074f8d92c2d71cf6223', 124417, 17),
    'B60D': ('4f7f8e5c19fe27157f0c30aec90dd5ca8720765ac9046877651cc84698c261b8', 208148, 20),
    'B60E': ('ce7446378a3f04bd02b79fa935dd31b8648c6bbb2f65c9e4f829bc7b796cb8f4', 102586, 18),
}
MODELS = {
    'CF': 'CF', 'CF_background': 'B', 'CFR': 'R', 'CF_both_R_background': 'BR'
}
ENDPOINTS = ('mapped_mass_fixed12', 'hellinger_composition_fixed12', 'regional_wing_Q_fixed8')
COMPONENTS = ('total_gain', 'genus_gain', 'within_gain', 'conditional_profile_gain', 'overlap_weight_gain', 'genus_support_transition_gain')
ROLES = {c: ('total' if c == 'total_gain' else 'subtotal' if c == 'within_gain' else 'additive') for c in COMPONENTS}
NUMERIC = {'error', 'areas', 'groups', 'baseline_error', 'candidate_error', 'gain', 'relative_error_reduction', 'positive_groups', 'negative_groups', 'zero_groups', 'leave_one_group_gain_min', 'leave_one_group_gain_max', 'mean_gain', 'signed_net_gain_share', 'roster_species', 'common_positive_units', 'observed_absent_units', 'level2', 'all_areas', 'eligible_areas', 'degenerate_areas', 'observed_empty_areas', 'composition_eligible_areas', 'wing_eligible_areas'}
BOOL = {'informative_composition_group', 'informative_wing_group'}
TOL = 1e-11

class Audit:
    def __init__(self):
        self.values = 0
        self.numeric = 0
        self.max_abs = 0.0
        self.max_scaled = 0.0
        self.maximum_key = None
        self.sections = {}
    def check(self, got, expected, key):
        self.values += 1
        if isinstance(expected, bool):
            if isinstance(got, str) and got in ('True', 'False', 'true', 'false'):
                got = got.lower() == 'true'
            assert got is expected, (key, got, expected)
        elif expected is None:
            assert got is None or got == '', (key, got, expected)
        elif isinstance(expected, (int, float)):
            actual = float(got)
            assert math.isfinite(actual) and math.isfinite(expected), (key, got, expected)
            difference = abs(actual - expected)
            scaled = difference / max(1.0, abs(expected))
            self.numeric += 1
            if difference > self.max_abs:
                self.max_abs, self.maximum_key = difference, key
            self.max_scaled = max(self.max_scaled, scaled)
            assert scaled <= TOL, (key, got, expected, difference)
        else:
            assert got == expected, (key, got, expected)
    def begin(self):
        return self.values, self.numeric
    def finish(self, label, mark):
        self.sections[label] = {'checked_values': self.values-mark[0], 'numeric_values': self.numeric-mark[1]}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def archive(path, stage, audit):
    data = Path(path).read_bytes()
    wanted, size, entries = SPECS[stage]
    audit.check(len(data), size, stage+'/zip_bytes')
    audit.check(digest(data), wanted, stage+'/zip_sha256')
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        audit.check(z.testzip(), None, stage+'/crc')
        members = [x for x in z.infolist() if not x.is_dir()]
        names = [Path(x.filename).name for x in members]
        assert len(names) == len(set(names)), (stage, 'duplicate basenames')
        saved = {Path(x.filename).name: z.read(x) for x in members}
    manifest = json.loads(saved['output_manifest.json'])['files_sha256']
    audit.check(len(manifest), entries, stage+'/manifest_count')
    for name, sha in manifest.items():
        audit.check(digest(saved[name]), sha, stage+'/manifest/'+name)
    return saved


def read_csv(data):
    return list(csv.DictReader(io.StringIO(data.decode('utf-8'))))


def table(src, name):
    return read_csv(src[name])


def number(value):
    return None if value == '' or value is None else float(value)


def mean(values):
    values = list(values)
    assert values
    return math.fsum(values)/len(values)


def statistics(gains, threshold=0.0):
    gains = list(gains)
    assert len(gains)>1
    deleted = [mean(gains[:i]+gains[i+1:]) for i in range(len(gains))]
    return {'mean_gain': mean(gains), 'positive_groups': sum(x>threshold for x in gains),
            'negative_groups': sum(x<-threshold for x in gains),
            'zero_groups': sum(-threshold<=x<=threshold for x in gains),
            'groups': len(gains), 'leave_one_group_gain_min': min(deleted),
            'leave_one_group_gain_max': max(deleted)}


def unique(rows, keys):
    indexed = {tuple(str(row[k]) for k in keys): row for row in rows}
    assert len(indexed) == len(rows), ('duplicate output key', keys)
    return indexed


def compare_table(path, expected, keys, audit):
    mark = audit.begin()
    got = read_csv(path.read_bytes())
    audit.check(len(got), len(expected), path.name+'/rows')
    g = unique(got, keys)
    e = unique(expected, keys)
    assert set(g) == set(e), (path.name, 'keys', set(g)-set(e), set(e)-set(g))
    for key in sorted(e):
        assert set(g[key]) == set(e[key]), (path.name, 'columns', set(g[key]), set(e[key]))
        for col, val in e[key].items():
            audit.check(g[key][col], val, path.name+'/'+str(key)+'/'+col)
    audit.finish(path.name, mark)
    return got


def structure(got, expected, key, audit):
    if isinstance(expected, dict):
        assert set(got)==set(expected), (key,'structure keys',set(got),set(expected))
        for k,v in expected.items():
            structure(got[k],v,key+'/'+k,audit)
    elif isinstance(expected, list):
        audit.check(len(got),len(expected),key+'/length')
        for i,(g,e) in enumerate(zip(got,expected)):
            structure(g,e,key+'/'+str(i),audit)
    else:
        audit.check(got,expected,key)


def check_figure_and_embedded_tables(out, expected, result, audit):
    mark=audit.begin()
    for filename,(rows,keys) in expected.items():
        jsonkey=filename.removesuffix('.csv')
        if jsonkey in result:
            got=result[jsonkey]
            gi,ei=unique(got,keys),unique(rows,keys)
            assert set(gi)==set(ei),(jsonkey,'embedded row keys')
            for key in ei:
                structure(gi[key],ei[key],'result_table/'+jsonkey+'/'+str(key),audit)
        if 'table_row_counts' in result:
            audit.check(result['table_row_counts'][filename],len(rows),'result_row_count/'+filename)
    f=json.loads((out/'figure_data.json').read_text())
    audit.check(f['figure'],'b60f_resource_prediction_synthesis','figure/name')
    audit.check(f['new_scores'],False,'figure/new_scores')
    audit.check(f['rendering_library'],'matplotlib','figure/rendering_library')
    assert isinstance(f['matplotlib_version'],str) and f['matplotlib_version']
    audit.check(len(f['panel_data']),5,'figure/panels')
    panels={x['panel']:x for x in f['panel_data']}
    assert set(panels)==set('ABCDE')
    all_errors=expected['model_errors.csv'][0]
    all_contrasts=expected['fixed_contrasts.csv'][0]
    for i,endpoint in enumerate(ENDPOINTS):
        panel=panels['ABC'[i]]
        data=[r for r in all_errors if r['endpoint']==endpoint]
        focal=next(r for r in all_contrasts if r['comparison']=='own_food_given_shared' and r['endpoint']==endpoint)
        annotation=f"B to BR: {focal['relative_error_reduction']:.1%} lower error; {focal['positive_groups']}/{focal['groups']} groups improve"
        want={'panel':'ABC'[i], 'endpoint':endpoint,'models':data,
              'annotations':[f"{r['error']:.6f}" if i else f"{r['error']:.4f}" for r in data],
              'focal_annotation':annotation,'axis_starts_at_zero':True}
        structure(panel,want,'figure/'+want['panel'],audit)
    additive=('genus_gain','conditional_profile_gain','overlap_weight_gain','genus_support_transition_gain')
    at=[next(r for r in expected['composition_attribution.csv'][0] if r['component']==c) for c in additive]
    want={'panel':'D','components':at,'labels':['Genus\nproportions','Congeneric\nallocation','Overlap\nweight','Support\ntransitions'],'additive_components_only':True}
    structure(panels['D'],want,'figure/D',audit)
    genera=('Artibeus','Carollia','Glossophaga','Sturnira')
    gt=[next(r for r in expected['genus_attribution.csv'][0] if r['genus']==g and r['component']=='conditional_profile_gain') for g in genera]
    want={'panel':'E','genera':gt,'singletons_omitted_only_from_figure':['Chiroderma','Leptonycteris'],'zero_axis':True}
    structure(panels['E'],want,'figure/E',audit)
    svgroot=ET.fromstring((out/'b60f_resource_prediction_synthesis.svg').read_text())
    visible='\n'.join(''.join(n.itertext()) for n in svgroot.iter() if n.tag.rsplit('}',1)[-1]=='text')
    for panel in f['panel_data'][:3]:
        for text in panel['annotations']+[panel['focal_annotation']]:
            assert text in visible,('SVG displayed annotation missing',text)
    for row in at:
        text=f"{row['mean_gain']:+.7f}  ({row['signed_net_gain_share']:.1%})"
        assert text in visible,('SVG attribution annotation missing',text)
    for row in gt:
        text=f"{row['mean_gain']:+.7f}  |  {row['positive_groups']}/6 improve"
        assert text in visible,('SVG genus annotation missing',text)
    for text in ('SUPPORT STOP: 6 informative geographic groups < unchanged minimum 8.', 'All results remain descriptive.', 'Percentages partition the known net gain; no extra accuracy gain.', 'CF  No food','B  Shared food','R  Own food','BR  Both'):
        assert text in visible,('SVG scope or model label missing',text)
    audit.finish('figure_data_annotations_and_embedded_numeric_tables',mark)


def build_expected(c, d, e, audit):
    cj, dj, ej = (json.loads(x['result.json']) for x in (c,d,e))
    mark = audit.begin()
    cm = table(c, 'group_errors.csv')
    dm = table(d, 'group_model_errors.csv')
    dc = table(d, 'group_contrasts.csv')
    eg = table(e, 'group_components.csv')
    egg = table(e, 'genus_group_components.csv')
    es = table(e, 'area_support.csv')
    ep = table(e, 'genus_summary.csv')
    for label, rows, n, keys in [('c_groups',cm,33,['endpoint','level2']), ('d_models',dm,132,['endpoint','level2','model']), ('d_contrasts',dc,66,['comparison','endpoint','level2']), ('e_groups',eg,6,['level2']), ('e_genus_groups',egg,36,['genus','level2']), ('e_support',es,58,['area']), ('e_genus_summary',ep,6,['genus'])]:
        audit.check(len(rows),n,label+'/rows')
        unique(rows,keys)
    dmi=unique(dm,['endpoint','level2','model'])
    for r in cm:
        for model in ('CF','CFR'):
            other=dmi[(r['endpoint'],r['level2'],model)]
            audit.check(number(other['error']),number(r[model+'_error']),'cross_C_D_group/'+r['endpoint']+'/'+r['level2']+'/'+model)
            for k in ('eligible_areas','all_areas','degenerate_areas'):
                audit.check(int(other[k]),int(r[k]),'cross_C_D_group_support/'+r['endpoint']+'/'+r['level2']+'/'+model+'/'+k)
            audit.check(other['status'],r['status'],'cross_C_D_group_status/'+r['endpoint']+'/'+r['level2']+'/'+model)
    dci=unique(dc,['comparison','endpoint','level2'])
    for r in eg:
        other=dci[('own_food_given_shared','hellinger_composition_fixed12',r['level2'])]
        audit.check(float(r['total_gain']),float(other['gain']),'cross_D_E_group_gain/'+r['level2'])
        audit.check(int(r['areas']),int(other['eligible_areas']),'cross_D_E_group_support/'+r['level2'])
    errors=[]
    for endpoint in ENDPOINTS:
        for model,label in MODELS.items():
            v=dj['endpoint_model_summaries'][endpoint][model]
            active=[r for r in dm if r['endpoint']==endpoint and r['model']==model and int(r['eligible_areas'])>0]
            audit.check(mean(float(r['error']) for r in active),v['error'],f'source_model_reaggregation/{endpoint}/{model}/error')
            audit.check(len(active),v['groups'],f'source_model_reaggregation/{endpoint}/{model}/groups')
            audit.check(sum(int(r['eligible_areas']) for r in active),v['areas'],f'source_model_reaggregation/{endpoint}/{model}/areas')
            if model in ('CF','CFR'):
                prior=cj['endpoint_summaries'][endpoint]
                audit.check(v['error'],prior[model+'_error'],f'cross_C_D/{endpoint}/{model}')
            errors.append(dict(source_stage='B60D',endpoint=endpoint,model=model,model_label=label,error=v['error'],areas=v['areas'],groups=v['groups'],status=v['status']))
    contrasts=[]
    gc=[]
    for stage,comparison,role,baseline,candidate,rows,summary in [
        ('B60C','own_food_vs_no_resource','provenance','CF','CFR',cm,cj['endpoint_summaries']),
        *[('B60D',name,v['role'],v['baseline'],v['candidate'],[r for r in dc if r['comparison']==name],v['endpoint_summaries']) for name,v in dj['comparisons'].items()]
    ]:
        for r in rows:
            common=dict(source_stage=stage,comparison=comparison,role=role,baseline=baseline,candidate=candidate,endpoint=r['endpoint'],level2=int(r['level2']),all_areas=int(r['all_areas']),eligible_areas=int(r['eligible_areas']),degenerate_areas=int(r['degenerate_areas']),status=r['status'])
            common.update(baseline_error=number(r['CF_error' if stage=='B60C' else 'baseline_error']),candidate_error=number(r['CFR_error' if stage=='B60C' else 'candidate_error']),gain=number(r['gain']))
            gc.append(common)
        for endpoint in ENDPOINTS:
            v=summary[endpoint]
            active=[r for r in gc if r['source_stage']==stage and r['comparison']==comparison and r['endpoint']==endpoint and r['eligible_areas']>0]
            metrics=statistics(r['gain'] for r in active)
            b=v['CF_error' if stage=='B60C' else 'baseline_error']
            cand=v['CFR_error' if stage=='B60C' else 'candidate_error']
            for key,calc in [('gain',metrics['mean_gain']),('baseline_error',mean(r['baseline_error'] for r in active)),('candidate_error',mean(r['candidate_error'] for r in active)),('relative_error_reduction',metrics['mean_gain']/b),('positive_groups',metrics['positive_groups']),('groups',metrics['groups']),('areas',sum(r['eligible_areas'] for r in active))]:
                target={'baseline_error':b,'candidate_error':cand}.get(key,v.get(key))
                audit.check(calc,target,f'source_contrast_reaggregation/{stage}/{comparison}/{endpoint}/{key}')
            for i,key in enumerate(('leave_one_group_gain_min','leave_one_group_gain_max')):
                audit.check(metrics[key],v['leave_one_group_gain_range'][i],f'source_contrast_reaggregation/{stage}/{comparison}/{endpoint}/{key}')
            audit.check(b-cand,v['gain'],f'source_contrast_identity/{stage}/{comparison}/{endpoint}')
            contrasts.append(dict(source_stage=stage,comparison=comparison,role=role,baseline=baseline,candidate=candidate,endpoint=endpoint,baseline_error=b,candidate_error=cand,gain=v['gain'],relative_error_reduction=v['relative_error_reduction'],positive_groups=v['positive_groups'],groups=v['groups'],areas=v['areas'],leave_one_group_gain_min=v['leave_one_group_gain_range'][0],leave_one_group_gain_max=v['leave_one_group_gain_range'][1],status=v['status']))
    components=[]
    genus=[]
    total=ej['component_summaries']['total_gain']['mean_gain']
    for comp in COMPONENTS:
        v=ej['component_summaries'][comp]
        metrics=statistics((float(r[comp]) for r in eg),1e-12)
        for k,value in metrics.items():
            target=v['leave_one_group_gain_range'][0 if k.endswith('_min') else 1] if k.startswith('leave_one_group') else v[k]
            audit.check(value,target,'source_E_component_reaggregation/'+comp+'/'+k)
        audit.check(v['mean_gain']/total,v['signed_net_gain_share'],'source_E_component_share/'+comp)
        components.append(dict(source_stage='B60E',component=comp,component_role=ROLES[comp],mean_gain=v['mean_gain'],signed_net_gain_share=v['signed_net_gain_share'],positive_groups=v['positive_groups'],negative_groups=v['negative_groups'],zero_groups=v['zero_groups'],groups=v['groups'],leave_one_group_gain_min=v['leave_one_group_gain_range'][0],leave_one_group_gain_max=v['leave_one_group_gain_range'][1]))
    for name,info in ej['genus_summaries'].items():
        prior=next(r for r in ep if r['genus']==name)
        for comp in COMPONENTS:
            v=info['component_summaries'][comp]
            active=[r for r in egg if r['genus']==name]
            metrics=statistics((float(r[comp]) for r in active),1e-12)
            audit.check(len(active),6,'fixed_genus_denominator/'+name)
            audit.check(sum(int(r['areas']) for r in active),27,'fixed_genus_area_denominator/'+name)
            for k,value in metrics.items():
                target=v['leave_one_group_gain_range'][0 if k.endswith('_min') else 1] if k.startswith('leave_one_group') else v[k]
                audit.check(value,target,'source_E_genus_reaggregation/'+name+'/'+comp+'/'+k)
            audit.check(float(prior[comp]),v['mean_gain'],'source_E_genus_csv/'+name+'/'+comp)
            audit.check(v['mean_gain']/total,v['signed_net_gain_share'],'source_E_genus_share/'+name+'/'+comp)
            if info['roster_species']==1 and comp in ('within_gain','conditional_profile_gain','overlap_weight_gain','genus_support_transition_gain'):
                audit.check(v['mean_gain'],0,'singleton/'+name+'/'+comp)
            genus.append(dict(source_stage='B60E',component=comp,component_role=ROLES[comp],mean_gain=v['mean_gain'],signed_net_gain_share=v['signed_net_gain_share'],positive_groups=v['positive_groups'],negative_groups=v['negative_groups'],zero_groups=v['zero_groups'],groups=v['groups'],leave_one_group_gain_min=v['leave_one_group_gain_range'][0],leave_one_group_gain_max=v['leave_one_group_gain_range'][1],genus=name,roster_species=info['roster_species'],areas=27,common_positive_units=info['common_positive_units'],observed_absent_units=info['observed_absent_units']))
    for comp in COMPONENTS:
        audit.check(math.fsum(v['component_summaries'][comp]['mean_gain'] for v in ej['genus_summaries'].values()),ej['component_summaries'][comp]['mean_gain'],'genus_sum/'+comp)
    audit.check(math.fsum(ej['component_summaries'][comp]['mean_gain'] for comp in COMPONENTS if ROLES[comp]=='additive'),total,'four_additive_components')
    audit.check(total,dj['comparisons']['own_food_given_shared']['endpoint_summaries']['hellinger_composition_fixed12']['gain'],'cross_D_E_total_gain')
    support=[]
    for level in sorted({int(r['level2']) for r in es}):
        rows=[r for r in es if int(r['level2'])==level]
        keep=sum(r['status']=='RETAINED' for r in rows)
        empty=sum(r['status']=='OBSERVED_EMPTY' for r in rows)
        wing=next(r for r in cm if r['endpoint']=='regional_wing_Q_fixed8' and int(r['level2'])==level)
        audit.check(len(rows),keep+empty,'support_status_exhaustive/'+str(level))
        audit.check(keep,sum(float(r['observed_total'])>0 for r in rows),'support_observed_mass/'+str(level))
        support.append(dict(level2=level,all_areas=len(rows),observed_empty_areas=empty,composition_eligible_areas=keep,wing_eligible_areas=int(wing['eligible_areas']),informative_composition_group=bool(keep),informative_wing_group=int(wing['eligible_areas'])>0))
    for k,expected in [('all_areas',58),('observed_empty_areas',31),('composition_eligible_areas',27),('wing_eligible_areas',27),('informative_composition_group',6),('informative_wing_group',6)]:
        audit.check(sum(r[k] for r in support),expected,'support_total/'+k)
    audit.check(cj['primary_transfer_status'],'SUPPORT_STOP','source_C_stop')
    audit.check(dj['primary_transfer_status'],'SUPPORT_STOP','source_D_stop')
    audit.check(ej['broad_transfer_status'],'SUPPORT_STOP','source_E_stop')
    audit.check(cj['support']['minimum_informative_geographic_groups'],8,'source_C_gate')
    audit.check(ej['support']['minimum_informative_groups'],8,'source_E_gate')
    ledger=[]
    source_objs={'B60C':cj,'B60D':dj,'B60E':ej}
    source_bytes={'B60C':c,'B60D':d,'B60E':e}
    for r in contrasts:
        stage,endpoint=r['source_stage'],r['endpoint']
        pointer=(f'/endpoint_summaries/{endpoint}/relative_error_reduction' if stage=='B60C' else f"/comparisons/{r['comparison']}/endpoint_summaries/{endpoint}/relative_error_reduction")
        value=source_objs[stage]
        for step in pointer.split('/')[1:]:
            value=value[step]
        audit.check(value,r['relative_error_reduction'],'claim_pointer/'+stage+'/'+endpoint+'/'+r['comparison'])
        ledger.append({'claim_id':f"{stage}_{r['comparison']}_{endpoint}",'statement':'Saved relative error reduction','contrast':r['comparison'],'endpoint':endpoint,'population':'fixed8 measured-wing species' if endpoint==ENDPOINTS[2] else 'fixed12 species','estimate':value,'baseline':r['baseline'],'denominator':r['baseline_error'],'improving_groups':r['positive_groups'],'source_stage':stage,'source_file':'result.json','source_sha256':digest(source_bytes[stage]['result.json']),'source_key':pointer,'status':'DESCRIPTIVE_KNOWN_RESULT','interpretation_limit':f"{r['role']}; {r['areas']} areas in {r['groups']} groups; no new independent replication; endpoint scales differ"})
    for r in components:
        pointer=f"/component_summaries/{r['component']}/signed_net_gain_share"
        value=ej
        for step in pointer.split('/')[1:]:
            value=value[step]
        audit.check(value,r['signed_net_gain_share'],'claim_pointer/B60E/'+r['component'])
        ledger.append({'claim_id':f"B60E_{r['component']}",'statement':f"Saved signed net-gain share ({r['component_role']})",'contrast':'own_food_given_shared','endpoint':r['component'],'population':'fixed12 species in six genera','estimate':value,'baseline':'CF_background','denominator':total,'improving_groups':r['positive_groups'],'source_stage':'B60E','source_file':'result.json','source_sha256':digest(e['result.json']),'source_key':pointer,'status':'DESCRIPTIVE_KNOWN_ATTRIBUTION','interpretation_limit':'Share of known net gain, not additional accuracy or variance explained; total/within subtotal are not additive peers'})
    audit.finish('source_reaggregations_and_cross_stage_checks',mark)
    return {'model_errors.csv':(errors,['endpoint','model']), 'fixed_contrasts.csv':(contrasts,['source_stage','comparison','endpoint']), 'composition_attribution.csv':(components,['component']), 'genus_attribution.csv':(genus,['genus','component']), 'group_contrasts.csv':(gc,['source_stage','comparison','endpoint','level2']), 'support_by_group.csv':(support,['level2']), 'claim_ledger.csv':(ledger,['claim_id'])}


def main():
    assert len(sys.argv)==6, __doc__
    cpath,dpath,epath,opath,apath=map(Path,sys.argv[1:])
    out=Path(opath)
    a=Audit()
    mark=a.begin()
    c,d,e=[archive(path,stage,a) for path,stage in zip((cpath,dpath,epath),SPECS)]
    a.finish('source_archives_and_55_manifest_entries',mark)
    expected=build_expected(c,d,e,a)
    for name,(rows,keys) in expected.items():
        compare_table(out/name,rows,keys,a)
    mark=a.begin()
    result=json.loads((out/'result.json').read_text())
    flags={'stage':'B60F','synthesis_status':'COMPLETE_DESCRIPTIVE_SYNTHESIS','known_results_only':True,'new_models_fit':False,'new_endpoint_scores':False,'new_hypothesis_tests':False,'new_independent_geographic_groups':0,'independent_ecological_replications_added':0,'broad_transfer_status':'SUPPORT_STOP','minimum_informative_groups':8,'retained_informative_groups':6,'all_results_descriptive':True}
    for key,val in flags.items():
        a.check(result[key],val,'result_flags/'+key)
    a.finish('result_scope_flags',mark)
    check_figure_and_embedded_tables(out,expected,result,a)
    mark=a.begin()
    manifest=json.loads((out/'output_manifest.json').read_text())['files_sha256']
    for name,sha in manifest.items():
        a.check(digest((out/name).read_bytes()),sha,'output_manifest/'+name)
    for ext in ('svg','png','pdf'):
        p=out/('b60f_resource_prediction_synthesis.'+ext)
        assert p.is_file() and p.stat().st_size>1000,(ext,'missing figure')
    svg=(out/'b60f_resource_prediction_synthesis.svg').read_text()
    root=ET.fromstring(svg)
    assert root.tag.endswith('svg')
    for item in root.iter():
        assert not item.tag.endswith('script'), 'script in scientific SVG'
        for k,v in item.attrib.items():
            if k.endswith('href'):
                assert not v.startswith(('http:','https:','//')), 'external figure dependency'
    assert (out/'b60f_resource_prediction_synthesis.png').read_bytes().startswith(b'\x89PNG\r\n\x1a\n')
    assert (out/'b60f_resource_prediction_synthesis.pdf').read_bytes().startswith(b'%PDF-')
    a.finish('output_manifest_and_figure_containers',mark)
    audit={'stage':'B60F','status':'PASS','independent_implementation':True,'imports_main_analysis':False,'method':'Standard-library CSV parsing, scalar fsum group aggregation, and direct archive/result comparisons; no new outcome scoring','checked_values':a.values,'numeric_values':a.numeric,'maximum_absolute_difference':a.max_abs,'maximum_scaled_difference':a.max_scaled,'maximum_absolute_difference_key':a.maximum_key,'tolerance':TOL,'sections':a.sections,'source_manifest_entries':55,'table_rows':{n:len(v[0]) for n,v in expected.items()},'source_archive_sha256':{s:SPECS[s][0] for s in SPECS},'broad_transfer_status':'SUPPORT_STOP','new_models_fit':False,'new_hypothesis_tests':False,'review_script_sha256':digest(Path(__file__).read_bytes())}
    Path(apath).parent.mkdir(parents=True,exist_ok=True)
    Path(apath).write_text(json.dumps(audit,indent=2,sort_keys=True)+'\n')
    print(json.dumps(audit,indent=2,sort_keys=True))

if __name__=='__main__':
    main()
