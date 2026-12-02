"""Post-outcome aggregate detector-odds sensitivity; no physical altitude calibration."""
import hashlib, io, json, math, sys, zipfile
from pathlib import Path
from math import fsum

PIN='59bed4db4f9b58aa857a8d0521d4e0b178f7a395ab502190a47793b25a0a8ba0'
RECEIPT='c9640403280c088d31cc8a55262080158bdf8eaa2f4b2415c20e6f9674787a1b'
LABELS=['Pkuh_Pnat','Ppip','Ppyg']
K_VALUES=[1,1.25,1.5,2,3,5,10]
def sha(x):return hashlib.sha256(x).hexdigest()
def ck(x,m):
    if not x:raise ValueError(m)
def latent(Q,r):return Q/(Q+r*(1-Q))
def odds(Q):return Q/(1-Q)
def bounds(q1,q0,c,K):
    lo=fsum(w*(latent(a,K)-latent(b,1/K)) for a,b,w in zip(q1,q0,c))
    hi=fsum(w*(latent(a,1/K)-latent(b,K)) for a,b,w in zip(q1,q0,c))
    return lo,hi
def crossing(q1,q0,c):
    ck(bounds(q1,q0,c,1)[0]>0,'positive observed standardized contrast')
    a,b=0.,1.
    while bounds(q1,q0,c,math.exp(b))[0]>0:
        b*=2;ck(b<700,'finite root')
    for _ in range(100):
        m=(a+b)/2
        if bounds(q1,q0,c,math.exp(m))[0]>0:a=m
        else:b=m
    K=math.exp((a+b)/2);res=bounds(q1,q0,c,K)[0]
    ck(abs(res)<1e-12 and bounds(q1,q0,c,K*.9999)[0]>0 and bounds(q1,q0,c,K*1.0001)[0]<0,'root verification')
    return K,res

def main(path,out):
    raw=Path(path).read_bytes();ck(sha(raw)==PIN,'archive hash')
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        ck(z.testzip() is None,'CRC');b=z.read('receipt.json');ck(sha(b)==RECEIPT,'receipt hash');r=json.loads(b)
    ck(r['status']=='PARTIAL_SUPPORT_STOP' and r['within_label_habitat_screen'] is False and not r['support']['site']['pass'],'prior decision')
    dec=r['decomposition'];ck(dec['labels']==LABELS,'fixed label roster')
    h=dec['habitat'];ref=h['waterbody'];ans={}
    for name in ['forest','meadow']:
        d=h[name];p1,p0=d['p'],ref['p'];q1,q0=d['Q'],ref['Q']
        ck(all(0<q<1 for q in q1+q0) and all(p>0 for p in p1+p0),'interior proportions')
        ck(abs(fsum(p1)-1)<1e-12 and abs(fsum(p0)-1)<1e-12,'composition normalization')
        original=dec['contrasts'][name+'_waterbody']
        c=[(a+b)/2 for a,b in zip(p1,p0)]
        composition=fsum((a-b)*(u+v)/2 for a,b,u,v in zip(p1,p0,q1,q0))
        within=fsum(w*(a-b) for w,a,b in zip(c,q1,q0))
        ck(abs(within-original['within_label'])<1e-12 and abs(composition-original['composition'])<1e-12 and abs(within+composition-original['delta'])<1e-12,'archived decomposition')
        label={}
        for s,a,b in zip(LABELS,q1,q0):
            factor=odds(a)/odds(b);K=math.sqrt(factor)
            ck(factor>1 and abs(latent(a,K)-latent(b,1/K))<1e-12,'label threshold identity')
            label[s]={'Q_h':a,'Q_water':b,'required_relative_detection_odds_factor':factor,'minimum_symmetric_K':K}
        weight_cases={}
        for tag,w in [('midpoint_recorded_composition',c),('equal_label',[1/3]*3)]:
            K,res=crossing(q1,q0,w);tab=[]
            for k in K_VALUES:
                lo,hi=bounds(q1,q0,w,k);ck(lo<=hi+1e-12,'ordered bounds');tab.append({'K':k,'lower':lo,'upper':hi})
            ck(all(a['lower']>=b['lower']-1e-12 and a['upper']<=b['upper']+1e-12 for a,b in zip(tab,tab[1:])),'nested bounds')
            weight_cases[tag]={'weights':w,'unadjusted':bounds(q1,q0,w,1)[0],'K_zero':K,'max_between_habitat_odds_ratio_at_threshold':K*K,'root_residual':res,'bounds':tab}
        ans[name+'_waterbody']={'label':label,'standardized':weight_cases}
    result={'status':'COMPLETE_DESCRIPTIVE_SENSITIVITY_ONLY','protocol':'a81cabb6d78667f276f4812d67f4b86846e33fed','source_sha256':PIN,'source_receipt_sha256':RECEIPT,'scope':'Aggregate effective diagonal detection-odds model; conditional recorded composition; not empirically calibrated or sampling intervals. Site support stop unchanged.','contrasts':ans}
    Path(out).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');return result
if __name__=='__main__':
    if len(sys.argv)!=3:raise SystemExit('usage: detection_sensitivity_v3d.py V3CA.zip output.json')
    main(sys.argv[1],sys.argv[2])
