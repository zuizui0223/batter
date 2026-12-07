import collections,json,sys
from ips11b import workbook,PINS,records,norm,MONTHS,FOCUS
wb=workbook(PINS[0]);a=records(wb["data"])
D=collections.defaultdict(list)
for r in a:
    D[r["Tree identification"]].append(r)
K=collections.Counter((r["Tree identification"],r["Year"],norm(r["Month"])) for r in a)
bad=[]
for k,rr in D.items():
    species=collections.Counter(norm(r["Scientific name"]) for r in rr)
    cohort=collections.Counter(r["Planting year"] for r in rr)
    if len(species)!=1 or len(cohort)!=1 or len(rr)!=24:
        bad.append({"id":k,"n":len(rr),"species":dict(species),"planting_year":dict(cohort),"raw_names":dict(collections.Counter(str(r["Scientific name"]) for r in rr))})
res={"rows":len(a),"unique_id":len(D),"unique_time_keys":len(K),"duplicate_keys":[[k,n] for k,n in K.items() if n>1][:30],"id_size_counts":dict(collections.Counter(len(v) for v in D.values())),"bad_identity_count":len(bad),"bad_identities":bad,"normalized_names":dict(collections.Counter(norm(r["Scientific name"]) for r in a)),"ripe_missing":dict(collections.Counter(str(r["Intensity of ripe fruits"]) for r in a if type(r["Intensity of ripe fruits"]) is not int)),"metadata":[[str(x) if x is not None else None for x in r[:2]] for r in wb["metadata"].values if any(x is not None for x in r)]}
print("IPS11_DIAG="+json.dumps(res,ensure_ascii=False,separators=(",",":")),flush=True)
