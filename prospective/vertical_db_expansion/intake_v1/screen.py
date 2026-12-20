import csv,re,collections,unicodedata,html,json
from pathlib import Path
p=Path(__file__).parent
rs=list(csv.DictReader(open(p/'candidates.csv')))
def norm(s):
 return ''.join(c for c in unicodedata.normalize('NFKD',html.unescape(s).lower()) if c.isalnum() or c.isspace())
# Manual priority groups reviewed against indexed title IDs. Distinct DOI versions retained.
priority={29:'Thailand wind risk / bat insect stratification',79:'Thailand single species; auxiliary',85:'East Asian Rhinolophus/Hipposideros; check habitat-height',89:'Borneo forest; check stratum design',91:'Francis already native auxiliary',95:'Hodgkison original table pending',96:'Taï six-taxon native counts available',98:'Malawi elevational not canopy',179:'Nigeria three localities; no full taxon-by-height table',191:'Malaysia thesis; potential overlap with Pounsin',192:'Malaysia presentation; potential overlap',193:'Sarawak inventory; check height',197:'Madagascar isotope proxy; not direct height',206:'Kenya forest inventory; check method',244:'Malaysia Pounsin; source screened mixed methods',259:'Japan dam foraging heights; nonforest',260:'Japan Fuji acoustic frequency bins; raw counts pending',283:'Palanan existing binary',299:'Kenya semi-arid mast and ground; no raw data',405:'Makiling 2020 Table 5 presence recovered',425:'Borneo figs/fig-eaters; mixed taxa check',532:'Indonesia inventory; check method',557:'Ivory Coast conference two sites; campaign identity and table pending',630:'Malaysia understory only; horizontal inventory',622:'China suburban single-night activity; check height',635:'China cave echolocation; not canopy',645:'Thailand single species; auxiliary'}
# propagate only exact normalized title; do not collapse DOI records.
known={norm(rs[i]['title']):v for i,v in priority.items()}
bat=re.compile(r'\b(bats?|chiropter\w*|pteropod\w*|megachiropter\w*|microchiropter\w*|phyllostom\w*|morceg\w*|murcielag\w*|quir[oó]pter\w*|chauves? souris|flying fox\w*|rhinoloph\w*|hipposider\w*|myotis|pipistrell\w*)\b|コウモリ|蝙蝠|翼手|蝠类|蝠類')
vert=re.compile(r'vertic|stratifi|stratum|strata|canopy|understor|understore|height|above ground|altitud|dossel|sub bosque|dosel|sotobosque|hauteur|canop|鉛直|垂直|林冠|樹冠|飛翔高度|飞行高度')
region=re.compile(r'africa|afrotrop|kenya|nigeria|ivory coast|madagascar|malawi|congo|ghana|cameroon|sierra leone|malaysia|malayan|borneo|sarawak|sabah|thailand|philippin|luzon|makiling|palanan|indonesia|kalimantan|japan|fuji|china|taiwan|india|nepal|east asian|papua|asia|日本|富士|中国|タイ|アフリカ')
review=re.compile(r'peer review|editor.s evaluation|decision letter|author response|erratum|meta analysis|systematic review|review of|cumulative subject index')
for i,r in enumerate(rs):
 t=norm(r['title']); b=bool(bat.search(t));v=bool(vert.search(t));a=bool(region.search(t))
 if i in priority or t in known: status='priority_source_review';reason=priority.get(i,known.get(t))
 elif review.search(t):status='review_or_version_check';reason='title indicates review/editorial/related version; retain for citation chase'
 elif b and v:status='vertical_candidate';reason='bat and vertical/height terms; full abstract and original table needed'
 elif b:status='bat_related';reason='bat title without explicit vertical term; abstract may still contain relevant sampling'
 elif v:status='vertical_other_or_ambiguous';reason='vertical title without explicit bat label; mixed taxa possible'
 else:status='low_title_priority';reason='no explicit bat/vertical keyword; not final exclusion'
 r.update(row_index=i,title_stage=status,title_reason=reason,africa_asia_title_hint=int(a or i in priority),screen='title_triage_only',formal_admission='not_evaluated')
with open(p/'screen_660.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
print(collections.Counter(r['title_stage'] for r in rs))
print('regional hints',sum(r['africa_asia_title_hint'] for r in rs))
print('priority',[(r['row_index'],r['title']) for r in rs if r['title_stage']=='priority_source_review'])
