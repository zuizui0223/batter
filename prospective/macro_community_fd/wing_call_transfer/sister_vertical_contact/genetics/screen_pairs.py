"""Search the Europe PMC abstract index for nuclear/contact evidence in each frozen pair.

Run explicitly to refresh the dated discovery table. A returned abstract is a lead,
not an accepted record; zero hits do not establish absence or zero gene flow.
"""
import csv
import sys
import time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests

HERE = Path(__file__).resolve().parent
ROSTER = HERE.parents[1] / 'macro_inventory_20261203/sister_coverage.csv'
URL = 'https://www.ebi.ac.uk/europepmc/webservices/rest/search'


def search(pair):
    a, b = pair
    # Both epithets are allowed in abbreviated binomials; require the genus in
    # the title/abstract too. Distinct genera require both names in full.
    ga, ea = a.split('_')
    gb, eb = b.split('_')
    terms = f'TITLE_ABS:{ga} AND TITLE_ABS:{ea} AND TITLE_ABS:{eb}'
    if ga != gb:
        terms += f' AND TITLE_ABS:{gb}'
    terms += ' AND (TITLE_ABS:hybrid* OR TITLE_ABS:introgress* OR TITLE_ABS:admixt* OR TITLE_ABS:"gene flow")'
    params = dict(query=terms, format='json', pageSize=12)
    for attempt in range(3):
        try:
            response = requests.get(URL, params=params, timeout=20)
            response.raise_for_status()
            result = response.json()
            docs = result['resultList']['result']
            return [a,b,'searched',result['hitCount'],'|'.join(s.get('doi', s.get('id','')) for s in docs),
                    ' | '.join(s.get('title','') for s in docs),terms]
        except (requests.RequestException, ValueError, KeyError):
            time.sleep(1+attempt)
    return [a,b,'request_failed','','','',terms]


if __name__ == '__main__':
    rows = [(r['a'],r['b']) for r in csv.DictReader(ROSTER.open(encoding='utf8'))]
    cached = {}
    if '--retry-failed' in sys.argv and (HERE/'discovery.csv').exists():
        with (HERE/'discovery.csv').open(encoding='utf8',newline='') as source:
            old = csv.reader(source)
            next(old)
            cached = {(r[0],r[1]):r for r in old if r[2]=='searched'}
    pending = [r for r in rows if r not in cached]
    with ThreadPoolExecutor(max_workers=6) as pool:
        cached.update(zip(pending,pool.map(search,pending)))
    results = [cached[r] for r in rows]
    with (HERE/'discovery.csv').open('w',encoding='utf8',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(['a','b','status','hit_count','first_dois_or_ids','first_titles','query'])
        writer.writerows(results)
    print(f'{len(rows)} pairs; {sum(r[2]=="searched" for r in results)} completed')
