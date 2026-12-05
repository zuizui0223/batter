import pathlib,hashlib,itertools
base=pathlib.Path(__file__).with_name("stage_b55_global_lineage_turnover.py")
bb=base.read_bytes();assert hashlib.sha1(b"blob "+str(len(bb)).encode()+b"\0"+bb).hexdigest()=="00f6df7d4ce397914da189aee0b7ae0585417b61"
prefix=bb.decode().split('\nsrc={"range_cache_sha256"',1);assert len(prefix)==2
exec(compile(prefix[0],str(base),"exec"),globals())
assert known.sum()==1035
axes=["joint","stratum","diet"]
def axis(z,a):
 if a=="joint":return z
 return z.reshape(-1,4,3).sum(2 if a=="stratum" else 1)
def center(a,w):return a-w@a
def vv(a,w):return float(w@((center(a,w)**2).sum(1)))
def cross(a,b,w):return float(w@((center(a,w)*center(b,w)).sum(1)))
def refs(z,groups,active):
 m=np.zeros_like(z)
 for k in set(groups[active]):m[groups==k]=z[(groups==k)&active].mean(0)
 return m
def regional(p,keep,mode="block",pool="active",details=False):
 d=D.loc[keep].reset_index(drop=True);P=p["P"][keep];w=weights(d,mode);z=p["z"];result={};genusrows=[]
 for r in sorted(set(d.region)):
  j=d.region.to_numpy()==r;A=P[j];dr=d.loc[j].reset_index(drop=True);wr=w[j]/w[j].sum();active=np.asarray(A.sum(0)).ravel()>0
  poolmask=active if pool=="active" else np.asarray(p["P"][rg==r].sum(0)).ravel()>0
  f=refs(z,p["f"],poolmask);g=refs(z,p["g"],poolmask)
  y=A@z;fg=np.stack([A@p["F"],A@(p["G"]-p["F"]),A@(z-p["G"])],1)
  local=np.stack([A@f,A@(g-f),A@(z-g)],1);off=A@(g-p["G"])
  ck("regional_identity",local.sum(1)-y);ck("reference_offset",fg[:,2]-local[:,2]-off)
  v={}
  for a in axes:
   Y=axis(y,a);L=np.stack([axis(local[:,i],a) for i in range(3)],1);F=np.stack([axis(fg[:,i],a) for i in range(3)],1);O=axis(off,a)
   c=covar(L,wr);c0=covar(F,wr);T=vv(Y,wr)
   ck("local_variance",c.sum()-T);ck("global_variance",c0.sum()-T)
   s=L[:,2];s0=F[:,2];sv=vv(s,wr);ov=vv(O,wr);cv=2*cross(s,O,wr);ck("offset_variance",vv(s0,wr)-sv-ov-cv)
   v[a]={"total":T,"global":pack(c0),"local":pack(c),"offset":{"local_self":sv,"offset_self":ov,"cross_2":cv,"global_self":vv(s0,wr),"local_allocation":cross(s,Y,wr),"offset_allocation":cross(O,Y,wr)}}
   if details:
    su=0.;sy=0.;cs=np.zeros_like(s)
    for h in sorted(set(p["g"][active])):
     ix=(p["g"]==h)&active;delta=A[:,ix]@axis(z[ix]-g[ix],a);cs+=delta
     vy=cross(delta,Y,wr);vs=cross(delta,s,wr);sy+=vy;su+=vs
     genusrows.append({"region":r,"axis":a,"genus":h,"species":int(ix.sum()),"portfolio_heterogeneity":float(np.var(axis(z[ix],a),axis=0).sum()),"allocation":vy,"share_total":vy/T if T>1e-12 else None,"allocation_to_S":vs,"share_S":vs/sv if sv>1e-12 else None,"self":vv(delta,wr),"S_variance_without_genus":vv(s-delta,wr)})
    ck("genus_sum",cs-s);ck("genus_allocation",np.array([sy,su])-np.array([cross(s,Y,wr),sv]))
  result[r]={"cells":int(j.sum()),"species":int(active.sum()),"pool_species":int(poolmask.sum()),"families":len(set(p["f"][active])),"genera":len(set(p["g"][active])),"axes":v}
 return result,genusrows
def region_null(p,keep):
 d=D.loc[keep].reset_index(drop=True);P=p["P"][keep];w=weights(d);outn={}
 for r in sorted(set(d.region)):
  j=d.region.to_numpy()==r;A=P[j];wr=w[j]/w[j].sum();act=np.asarray(A.sum(0)).ravel()>0
  A=A[:,act];z=p["z"][act];groups=p["g"][act];g=refs(z,groups,np.ones(len(z),bool));m=np.asarray(A.T@wr).ravel()
  Q=(A.T@A.multiply(wr[:,None])).toarray()-np.outer(m,m)
  def st(zz):
   return np.array([np.sum(v*(Q@v)) for v in [axis(zz-g,a) for a in axes]])
  obs=st(z);ck("null_direct",obs-np.array([vv(A@axis(z-g,a),wr) for a in axes]))
  gr=[np.flatnonzero(groups==h) for h in sorted(set(groups))];mov=[i for i in gr if len({tuple(v) for v in z[i]})>1]
  choices=math.prod(math.factorial(len(i))//math.prod(math.factorial(k) for k in C.Counter(map(tuple,z[i])).values()) for i in mov)
  expect=np.zeros(3)
  for i in gr:
   if len(i)<2:continue
   q=Q[np.ix_(i,i)];factor=(len(i)*np.trace(q)-q.sum())/(len(i)-1)
   for a,k in zip(axes,range(3)):expect[k]+=factor*np.var(axis(z[i],a),axis=0).sum()
  ans={"species":len(z),"movable":sum(map(len,mov)),"groups":len(mov),"assignments":str(choices),"observed":obs.tolist(),"analytic_expected":expect.tolist()}
  if choices>=20:
   rng=np.random.default_rng(20261205);vals=[];seen=set()
   for _ in range(999):
    zz=z.copy()
    for i in mov:zz[i]=z[rng.permutation(i)];assert C.Counter(map(tuple,zz[i]))==C.Counter(map(tuple,z[i]))
    seen.add(hashlib.sha256(zz.tobytes()).digest());vals.append(st(zz))
   v=np.array(vals);mu=v.mean(0);sd=v.std(0);good=sd>1e-12;pv=np.full(3,np.nan)
   if good.any():
    mx=np.max(abs((v[:,good]-mu[good])/sd[good]),1);pv[good]=(1+(mx[:,None]>=abs((obs[good]-mu[good])/sd[good])).sum(0))/1000
   ans.update(gate="eligible" if good.any() else "degenerate",distinct=len(seen),mean=mu.tolist(),q025=np.quantile(v,.025,axis=0).tolist(),q975=np.quantile(v,.975,axis=0).tolist(),p_maxT=[float(x) if np.isfinite(x) else None for x in pv],p_Bonferroni6=[min(1.,float(x)*6) if np.isfinite(x) else None for x in pv])
  else:ans["gate"]="insufficient_assignments"
  outn[r]=ans
 return outn
def pw(a):
 b=np.array([x["block"] for x in a]);_,iv,k=np.unique(b,return_inverse=True,return_counts=True);w=1/(len(k)*k[iv]);ck("pair_weight",w.sum()-1);return w
def pstats(a):
 if not len(a):return {"pairs":0}
 w=pw(a);o=np.array([x["obs"] for x in a]);e=np.array([x["exp"] for x in a]);oo=w@o;ee=w@e
 return {"pairs":len(a),"blocks":len(set(x["block"] for x in a)),"transitions":len(set(x["transition"] for x in a)),"obs":oo.tolist(),"expected":ee.tolist(),"ratio":[float(x/y) if y>1e-12 else None for x,y in zip(oo,ee)]}
def compare_pairs(a,b,key):
 if not a or not b:return {"gate":"empty"}
 ea={};eb={}
 for v,d in [(a,ea),(b,eb)]:
  for x in v:d.setdefault(x[key],[]).append(x)
 keys=set(ea)&set(eb);aa=[x for x in a if x[key] in keys];bb=[x for x in b if x[key] in keys];w0=pw(a);mass=float(w0@np.array([x[key] in keys for x in a],float))
 ans={"keys":len(keys),"Europe_pairs":len(aa),"comparator_pairs":len(bb),"Europe_blocks":len(set(x["block"] for x in aa)),"comparator_blocks":len(set(x["block"] for x in bb)),"Europe_mass":mass}
 if len(aa)<20 or len(bb)<20 or min(ans["Europe_blocks"],ans["comparator_blocks"])<5 or mass<.1:ans["gate"]="support_stop";return ans
 w=pw(aa);km=C.Counter()
 for x,v in zip(aa,w):km[x[key]]+=v
 o=np.zeros((2,3));e=np.zeros_like(o)
 for k in sorted(keys):
  for i,d in enumerate([ea,eb]):
   v=d[k];ww=pw(v);o[i]+=km[k]*(ww@np.array([x["obs"] for x in v]));e[i]+=km[k]*(ww@np.array([x["exp"] for x in v]))
 # For Europe preserve original conditional global pair weights within matched key.
 o[0]=w@np.array([x["obs"] for x in aa]);e[0]=w@np.array([x["exp"] for x in aa]);ck("match_mass",sum(km.values())-1)
 ans.update(gate="eligible",observed=o.tolist(),expected=e.tolist(),ratio=[[float(x/y) if y>1e-12 else None for x,y in zip(a,b)] for a,b in zip(o,e)],difference=(o[0]-o[1]).tolist())
 return ans
def pairs(p,keep,step):
 d=D.loc[keep].reset_index(drop=True);P=p["P"][keep];z=p["z"];f=p["f"];g=p["g"]
 # actual binary membership, exact counts
 k=p["k"][keep].astype(int);K=P.multiply(k[:,None]).tocsr();K.data=np.round(K.data);K.eliminate_zeros();assert (K.data==1).all()
 fs=sorted(set(f));gs=sorted(set(g));FI=np.column_stack([f==x for x in fs]).astype(int);GI=np.column_stack([g==x for x in gs]).astype(int)
 FC=np.asarray(K@FI,int);GC=np.asarray(K@GI,int);Y=P@z;F=P@p["F"];G=P@(p["G"]-p["F"]);S0=P@(z-p["G"])
 rows=[];allp={};ret={}
 for r in sorted(set(d.region)):
  ix=np.flatnonzero(d.region.to_numpy()==r);lookup={(int(d.row.iloc[i]),int(d.col.iloc[i])):i for i in ix};act=np.asarray(K[ix].sum(0)).ravel()>0;gr=[np.flatnonzero((g==a)&act) for a in gs]
  vgen=np.zeros((len(z),3))
  for j in gr:
   if len(j)>1:vgen[j]=np.array([np.var(axis(z[j],a),axis=0).sum()*len(j)/(len(j)-1) for a in axes])
  counters=C.Counter();pairs0=[];delts=[];blocks=[]
  for i in ix:
   y,x=int(d.row.iloc[i]),int(d.col.iloc[i])
   for dy,dx in [(0,step),(step,-step),(step,0),(step,step)]:
    j=lookup.get((y+dy,x+dx))
    if j is None:continue
    counters["all"]+=1
    if k[i]!=k[j]:continue
    counters["same_richness"]+=1
    if not np.array_equal(FC[i],FC[j]):continue
    counters["same_family"]+=1
    ii=K.getrow(i).indices;jj=K.getrow(j).indices;leave=np.setdiff1d(ii,jj,assume_unique=True);enter=np.setdiff1d(jj,ii,assume_unique=True);m=len(leave);assert m==len(enter)
    if not m:counters["same_family_zero_turnover"]+=1;continue
    counters["same_family_positive"]+=1
    dy0=Y[j]-Y[i];df=F[j]-F[i];dg=G[j]-G[i];ds=S0[j]-S0[i];ck("pair_family_zero",df);ck("pair_identity",dy0-dg-ds)
    block=int(((y+dy/2)//8)*1000+(x+dx/2)//8)
    delts.append([np.dot(dy0,dy0),np.dot(dg,dy0),np.dot(ds,dy0)]);blocks.append(block)
    if not np.array_equal(GC[i],GC[j]):continue
    counters["same_genus_positive"]+=1;ck("pair_genus_zero",dg)
    d0=z[enter].sum(0)-z[leave].sum(0);ck("pair_direct",d0/k[i]-dy0)
    ck("pair_group_balance",GI[enter].sum(0)-GI[leave].sum(0))
    obs=[float(np.sum(axis(d0[None,:],a)**2)/(2*m)) for a in axes]
    exp=(vgen[np.r_[enter,leave]].sum(0)/(2*m)).tolist()
    off="diagonal" if dx and dy else "cardinal";fv=tuple(map(int,FC[i]));gv=tuple(map(int,GC[i]));pre=(int(k[i]),m,off)
    row={"region":r,"step":step,"row":y,"col":x,"dy":dy,"dx":dx,"block":block,"richness":int(k[i]),"replacements":m,"obs":obs,"exp":exp,"transition":str(sorted([tuple(leave),tuple(enter)])),"family_key":pre+fv,"concentration_key":pre+tuple(sorted(v for v in fv if v)),"genus_key":pre+gv}
    pairs0.append(row)
  if delts:
   w=pw([{"block":b} for b in blocks]);v=w@np.array(delts);ck("pair_delta_allocation",v[0]-v[1:].sum())
   family_delta={"mean_squared_change":float(v[0]),"allocation":v[1:].tolist(),"share":(v[1:]/v[0]).tolist() if v[0]>1e-12 else None}
  else:family_delta={}
  ret[r]={"census":dict(counters),"family_identical_positive":family_delta,"genus_identical_positive":pstats(pairs0)};allp[r]=pairs0;rows.extend(pairs0)
 match={}
 for r in sorted(set(allp)-{"Europe"}):
  match[r]={key:compare_pairs(allp["Europe"],allp[r],key) for key in ["family_key","concentration_key","genus_key"]}
 return {"regions":ret,"matches":match},rows
# exact finite population expectation toy
toy=np.array([[0.,1.],[1.,0.],[.3,.7],[.5,.5]]);coef=np.array([-1.,1.,-1.,1.]);ex=np.mean([np.sum((coef@toy[list(p)])**2) for p in itertools.permutations(range(4))])
ck("finite_population_expectation",ex-4/3*np.var(toy,axis=0).sum()*(coef@coef))
p=prep(known);keep,info=support(p,.8);assert keep.sum()==8422 and int((np.asarray(p["P"][keep].sum(0)).ravel()>0).sum())==869
report={"source":{"known":int(known.sum()),"cells":int(keep.sum()),"active":869,"support":info},"references":{},"null":{},"pairs":{}}
r,gr=regional(p,keep,details=True);report["references"]["primary"]=r;pd.DataFrame(gr).to_csv(out/"genus_contributions.csv",index=False)
report["top_genera"]={reg:{a:sorted([v for v in gr if v["region"]==reg and v["axis"]==a],key=lambda v:abs(v["allocation"]),reverse=True)[:10] for a in axes} for reg in r}
print("B56_REFERENCE",json.dumps({r:{a:{"global":v["axes"][a]["global"]["share"],"local":v["axes"][a]["local"]["share"],"offset":v["axes"][a]["offset"]} for a in axes} for r,v in r.items()},allow_nan=False),flush=True)
for tag,mask,cv,mode,pool,gedi in [("all_window_pool",known,.8,"block","all",False),("region_cells",known,.8,"region_cells","active",False),("coverage50",known,.5,"block","active",False),("no_split",known&nos,.8,"block","active",False),("exact_iucn",known&exact,.8,"block","active",False),("GEDI",known,.8,"block","active",True)]:
 pp=prep(mask);kk,_=support(pp,cv,gedi=gedi);report["references"][tag]=regional(pp,kk,mode,pool)[0]
report["null"]=region_null(p,keep)
for step in [1,4]:
 v,rows=pairs(p,keep,step);report["pairs"][str(step)]=v
 pd.DataFrame(rows).to_csv(out/("matched_pair_rows_"+str(step)+".csv.gz"),index=False,compression={"method":"gzip","mtime":0})
 print("B56_PAIRS",step,json.dumps(v,allow_nan=False),flush=True)
report["audit"]=audit;report["limits"]="Fixed range-map strategy profiles, regional pools and spatially adjacent pairs; signed covariance allocations and constrained comparisons, not evidence of causal adaptation, actual flight altitude or independent pairs."
(out/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False))
print("B56_HEAD",json.dumps({k:v for k,v in report.items() if k not in ("references","pairs")},allow_nan=False),flush=True)
for k,v in report["references"].items():print("B56_REF",k,json.dumps(v,allow_nan=False),flush=True)
