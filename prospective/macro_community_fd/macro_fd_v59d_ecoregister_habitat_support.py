"""V59D: exact-source support census, no abundance or habitat-response fit."""
import collections as C
import csv,hashlib,io,json,math,os,re,zipfile
from pathlib import Path
from urllib.parse import urlsplit,urlunsplit
import requests
import macro_fd_v59c_ecoregister_export as q

PINS={
"register":(895449,"88c508ef7fe800c822ab6afbc3327c81e49b25ca3b82864df53b591cda8c19fc",4128,"ref no,sample no,sample name,contributor,enterer,created,ecozone,country,state,land mass,latitude,longitude,habitat,altered habitat,protection,disturbance,life form,genus,qualifier,species,count,comments"),
"species":(52178,"2c97605dc3f233302d3df0e1b17ee87285499daa22cab6b6f6bbce7ba70e076d",593,"species,common name,extant or extinct,mass (g),mass N,mass source,female mass,female N,male mass,male N,samples,total count,ecozones,countries"),
"samples":(68861,"756328ff2a24a15ab2db7fe8abbb0300dfd9d8986ba57b1457dc0fa26870b73a",305,"ref no,sample no,sample name,contributor,enterer,created,ecozone,country,state,land mass,latitude,longitude,habitat,altered habitat,protection,disturbance,sampling methods,total count,richness,singletons,GSI richness,GW richness"),
"references":(53263,"746b0f5447835d23a6a898176bc6677375aba665e867d71afb22218ed5ffcb1a",204,"ref_no,contributor,enterer,created,authors,year,title,source,editors,vol,no,first_page,last_page,source_type,language,doi")
}
ART={
"wing":(15069663941,"fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09","primary_LSA_physical.csv","99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b","scientificName.iucn",["AR","WL_N_m2"],280),
"acoustic":(15310012081,"81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4","candidate_table.csv","69e15fab346a9c0b49aa7d9829763415a14cb5d1988b80b3223d4d9a3ae4fb74","Species",["PF","Call  Dur","BM"],329)}
q.OUT=Path("macro_fd_v59d_result.json")
q.O={"status":"START","contract":"a1be6bb6bf5507a736217deb4ccd7e524dc1456f","scope":"support census only; no source identifiers, coordinates, raw records or fitted outcomes","requests":[],"tables":[]}
O=q.O
def norm(s):return " ".join(s.casefold().split())
def read(b):
    t,enc=q.text_of(b);d=csv.Sniffer().sniff(t[:65536],delimiters=",\t;")
    r=csv.DictReader(io.StringIO(t,newline=""),dialect=d)
    assert r.fieldnames and len(r.fieldnames)==len(set(r.fieldnames))
    rows=list(r);assert all(None not in x and all(v is not None for v in x.values()) for x in rows)
    return r.fieldnames,rows
def get_sources():
    D={}
    with requests.Session() as s:
        s.headers["User-Agent"]="batter-V59D-public-source-replay/1.0"
        b,_=q.fetch(s,q.FORM,"public_form")
        a,p=q.form_query(b);u=urlsplit(a);a=urlunsplit((u.scheme,u.netloc,u.path,"",""))
        b,r=q.fetch(s,a,"public_bat_export",params=p)
        links=q.inspect(b,r,"export");assert len(links)==4,"four documented links required"
        for i,(u,l) in enumerate(links):
            b,r=q.fetch(s,u,"explicit_download_"+str(i+1))
            h=q.sha(b);hit=[k for k,v in PINS.items() if (len(b),h)==v[:2]]
            assert len(hit)==1,"exact source bytes differ from V59C"
            k=hit[0];assert k not in D
            headers,rows=read(b)
            assert headers==PINS[k][3].split(","),"source header mismatch"
            assert len(rows)==PINS[k][2]
            D[k]=rows
            r["verified_table"]=k;q.save()
    assert set(D)==set(PINS)
    return D
def positive(v):
    try:return math.isfinite(float(v)) and float(v)>0
    except (ValueError,TypeError):return False
def traits():
    sets={}
    for k,(i,h,m,hm,name,cols,n) in ART.items():
        url=f"https://api.github.com/repos/zuizui0223/batter/actions/artifacts/{i}/zip"
        with requests.get(url,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"},stream=True,timeout=(20,90)) as r:
            r.raise_for_status();b=bytearray()
            for x in r.iter_content(65536):
                b.extend(x);assert len(b)<=10*1024**2
        assert q.sha(b)==h
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            assert z.testzip() is None
            raw=z.read(m);assert q.sha(raw)==hm
        head,rows=read(raw)
        assert {name,*cols}<=set(head) and len(rows)==n
        names=[norm(x[name]).replace(" ","_") for x in rows if all(positive(x[c]) for c in cols)]
        assert len(names)==len(set(names))==n
        assert all(re.fullmatch(r"[a-z-]+_[a-z-]+",x) for x in names)
        sets[k]=set(names)
    assert len(sets["wing"]&sets["acoustic"])==164
    O["trait_roster"]={k:len(v) for k,v in sets.items()}
    O["trait_roster"]["joint"]=164
    return sets["wing"],sets["wing"]&sets["acoustic"]
def key(r):return (r["ref no"],r["sample no"])
def valid_key(k):return all(v.strip() for v in k)
def grouped(rows,f):
    d=C.defaultdict(list)
    for r in rows:d[f(r)].append(r)
    return d
def habitat(x):
    x=norm(x)
    f=bool(re.search(r"\b(?:forests?|woodlands?)\b",x))
    o=bool(re.search(r"\b(?:grasslands?|savannas?|savannahs?|steppes?|prairies?|deserts?|pastures?)\b",x))
    if f and o:return "both_terms"
    if re.search(r"\b(?:edges?|mosaics?|ecotones?|transitions?|transitional|mixed|unclear)\b",x):return "ambiguous"
    if f:return "forest"
    if o:return "open"
    return "nonmatching"
def label(r):
    s=norm(r["genus"]+" "+r["species"])
    if r["qualifier"].strip() or not positive(r["count"]):return None
    if not re.fullmatch(r"[a-z-]+ [a-z-]+",s):return None
    return s.replace(" ","_")
def tax_stats(x,wing,joint):
    names=set().union(*(a["names"] for a in x))
    def part(z):
        return {"species":len(z),"genera":len({s.split("_")[0] for s in z})}
    return {"samples":len(x),"samples_with_exact_positive_labels":sum(bool(a["names"]) for a in x),"samples_with_wing":sum(bool(a["names"]&wing) for a in x),"samples_with_joint":sum(bool(a["names"]&joint) for a in x),"exact":part(names),"wing":part(names&wing),"joint":part(names&joint)}
def support(strata,minimum,wing,joint):
    sel=[g for g in strata.values() if sum(r["habitat"]=="forest" for r in g)>=minimum and sum(r["habitat"]=="open" for r in g)>=minimum]
    a=[r for g in sel for r in g]
    assert len({r["key"] for r in a})==len(a)
    f=[r for r in a if r["habitat"]=="forest"];o=[r for r in a if r["habitat"]=="open"]
    fn=set().union(*(r["names"] for r in f));on=set().union(*(r["names"] for r in o))
    return {"minimum_samples_each_arm":minimum,"strata":len(sel),"references":len({r["key"][0] for r in a}),"countries":len({r["country"] for r in a}),"all":tax_stats(a,wing,joint),"forest":tax_stats(f,wing,joint),"open":tax_stats(o,wing,joint),"common_exact_species":len(fn&on),"common_wing_species":len(fn&on&wing),"common_joint_species":len(fn&on&joint)}
def census(D,wing,joint):
    reg=D["register"];sample=D["samples"];refs=D["references"]
    R=grouped(reg,key);S=grouped(sample,key);F=grouped(refs,lambda r:r["ref_no"])
    metadata={k:v[0] for k,v in S.items() if valid_key(k) and all(r==v[0] for r in v)}
    refids={k for k,v in F.items() if k.strip() and all(r==v[0] for r in v)}
    allkeys=set(R)|set(S)
    reused=grouped(allkeys,lambda k:k[1])
    O["keys"]={"register_rows":len(reg),"sample_rows":len(sample),"register_composite_keys":len(R),"sample_composite_keys":len(S),"register_blank_key_rows":sum(not valid_key(key(r)) for r in reg),"sample_blank_key_rows":sum(not valid_key(key(r)) for r in sample),"sample_no_reused_across_refs":sum(len({k[0] for k in v})>1 for v in reused.values()),"duplicate_metadata_identical_extra_rows":sum(len(v)-1 for k,v in S.items() if k in metadata),"conflicting_metadata_keys":sum(valid_key(k) and k not in metadata for k in S),"missing_sample_keys":len(set(R)-set(S)),"sample_keys_without_register":len(set(S)-set(R)),"reference_keys":len(F),"valid_reference_keys":len(refids),"register_keys_missing_reference":sum(k[0] not in refids for k in R)}
    # All sample metadata must agree with the corresponding register rows.
    reason=C.Counter();valid=[];hab_counts=C.Counter();methods=C.Counter();vocab=C.Counter();tax_excl=C.Counter()
    for k,rows in R.items():
        if not valid_key(k):reason["blank_key"]+=1;continue
        if k not in metadata:reason["missing_or_conflicting_sample_metadata"]+=1;continue
        s=metadata[k]
        if k[0] not in refids:reason["missing_or_conflicting_reference"]+=1;continue
        if any(norm(r[c])!=norm(s[c]) for r in rows for c in ["country","habitat","altered habitat"]):
            reason["register_sample_metadata_disagreement"]+=1;continue
        h=norm(s["habitat"])
        # Short categorical labels only, suppress text with numbers/long phrases.
        vocab[h if len(h)<=80 and re.fullmatch(r"[a-z /,;()&-]+",h) else "<other_or_long>"]+=1
        c=habitat(h);hab_counts[c]+=1
        m=norm(s["sampling methods"]);capture=bool(re.search(r"\bmist[- ]?net|\bharp trap|\bcapture",m));acoustic=bool(re.search(r"\bacoustic\b|\bultrasound\b|\bbat detector\b",m))
        methods["capture" if capture and not acoustic else "acoustic_or_mixed" if acoustic else "other_or_missing"]+=1
        if not capture or acoustic:reason["capture_method_not_explicit_or_mixed"]+=1;continue
        if c not in {"forest","open"}:reason["habitat_"+c]+=1;continue
        country=norm(s["country"])
        if not country:reason["blank_country"]+=1;continue
        names=set()
        for r in rows:
            if r["qualifier"].strip():tax_excl["nonblank_qualifier"]+=1
            elif not positive(r["count"]):tax_excl["nonpositive_count"]+=1
            elif label(r) is None:tax_excl["nonbinomial"]+=1
            else:names.add(label(r))
        # A valid sample means metadata-valid; taxonomic support counted separately.
        valid.append({"key":k,"country":country,"method":m,"habitat":c,"names":names})
    O["exclusion_reasons"]=dict(reason)
    O["habitat_class_counts_before_method_filter"]=dict(hab_counts)
    O["short_habitat_vocabulary"]=dict(sorted(vocab.items()))
    O["method_class_counts"]=dict(methods)
    O["taxon_exclusions_in_admitted_samples"]=dict(tax_excl)
    assert len(valid)+sum(reason.values())==len(R)
    strata=grouped(valid,lambda r:(r["key"][0],r["country"],r["method"]))
    O["unmatched_habitat_support"]={h:tax_stats([r for r in valid if r["habitat"]==h],wing,joint) for h in ("forest","open")}
    O["unmatched_habitat_support"]["all"]=tax_stats(valid,wing,joint)
    O["strata_count"]=len(strata)
    O["secondary_mixed"]=support(strata,1,wing,joint)
    p=support(strata,2,wing,joint);O["primary"]=p
    gates={"references_ge10":p["references"]>=10,"samples_ge60":p["all"]["samples"]>=60,"wing_species_ge20":p["all"]["wing"]["species"]>=20,"wing_genera_ge10":p["all"]["wing"]["genera"]>=10,"forest_wing_species_ge10":p["forest"]["wing"]["species"]>=10,"open_wing_species_ge10":p["open"]["wing"]["species"]>=10}
    O["primary_gates"]=gates;O["primary_pass"]=all(gates.values())
def main():
    q.save()
    try:
        D=get_sources();O["status"]="SOURCE_REPLAY_COMPLETE";q.save()
        w,j=traits();O["status"]="TRAIT_ROSTER_VERIFIED";q.save()
        census(D,w,j);O["status"]="SUPPORT_CENSUS_PASS" if O["primary_pass"] else "SUPPORT_CENSUS_STOP";q.save()
    except Exception as e:
        O["last_status"]=O["status"];O["status"]="SOURCE_OR_SCHEMA_STOP";O["error_type"]=type(e).__name__
        if isinstance(e,AssertionError):O["reason"]=str(e)[:160]
        q.save();raise
if __name__=="__main__":main()
