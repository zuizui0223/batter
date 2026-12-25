from common import *
dz=pd.read_csv(HERE.parent/'bandwidth_v2'/'inputs'/'dietz2004_digits.csv'); dz['k']=dz.taxon.str.lower().str.replace(' ','_').map(old); dz['r']=(dz.d3_lo+dz.d3_hi)/(dz.d5_lo+dz.d5_hi); dz=dz.dropna(subset=['r']).drop_duplicates('k').set_index('k').r
D['lr2']=D.lr.fillna(np.log(D.taxon_key.map(dz))); both=D.drop_duplicates('taxon_key'); b=both[both.lr.notna()&both.taxon_key.isin(dz.index)]; print('overlap check archive vs Dietz:',[(k,round(float(np.exp(v)),2),round(float(dz[k]),2)) for k,v in zip(b.taxon_key,b.lr)])
A=D[~D.hdc]; I_=A[(A.method=='acoustic')&(A.inv>=90)&(A.landscape_id!='Greensboro')]; P_=A[(A.method=='capture')&(A.fam=='Phyllostomidae')]; N_=A[(A.method=='capture')&(A.inv>=90)&(A.fam!='Phyllostomidae')]
rows=[]
def show(l,r,xs): 
    for x in xs: o=out(r,x); rows.append((l,x,*o,r['species'],r['forests'])); print(f'{l:52s} {x:22s}',fmt(o),'sp',r['species'],'forests',r['forests'])
print('\nD2 insect-eaters, voice against bone with European fingers')
s=I_.dropna(subset=['lb','lr2']); show('same species, voice alone',rankfit(s,['lb']),['lb']); show('same species, bone alone',rankfit(s,['lr2']),['lr2']); show('joint',rankfit(s,['lb','lr2']),['lb','lr2']); show('all with a finger value, bone alone',rankfit(I_,['lr2']),['lr2'])
u=s.drop_duplicates('taxon_key'); print('trait correlation',np.corrcoef(u.lb,u.lr2)[0,1].round(2))
s2=P_.dropna(subset=['lb','lr2']); show('phyllostomids same species, joint',rankfit(s2,['lb','lr2']),['lb','lr2'])
print('\nD3b order among pairs inside one foraging group')
def inside(d,x,l,col='guild'):
    d=d[d[col].notna()&(d[col]!='unknown')].copy(); d['panel_id']=d.panel_id+'|'+d[col]; r=test(d,x,l); print(l,{k:(round(float(v),3) if not isinstance(v,(str,int)) else v) for k,v in r.items() if k in('forests','species','dyads','similar','different','gap_p_shuffle','gap_p_tree','slope_p_shuffle','slope_p_tree','order_pct','order_p_shuffle','order_p_tree')}); rows.append((l,x,r['order_pct'],r['order_p_shuffle'],r['order_p_tree'],r['slope_p_tree'],r['species'],r['forests']))
inside(I_,'lb','insect-eaters, voice, inside guild'); inside(I_[I_.guild=='aerial'],'lb','aerial hawkers only, voice'); inside(P_,'lr','phyllostomids, bone, inside guild'); inside(P_,'lr','phyllostomids, bone, inside food group','g')
print('\nD4 does the slope differ between groups (common scale)')
def inter(ins,l):
    d=pd.concat([ins.assign(grpx='insect'),P_.assign(grpx='phyl')]); d['panel_id']=d.panel_id+'|'+d.grpx
    for x,n in [('lb','voice'),('lr2','bone')]:
        r=rankfit(d,[x],inter=([x],'grpx','phyl')); o=out(r,x+':phyl'); i=out(r,x); rows.append((l+' '+n,x+':phyl',*o,r['species'],r['forests'])); print(f'{l:26s} {n}: insect slope',fmt(i),'| phyllostomid minus insect',fmt(o),'sp',r['species'],'forests',r['forests'])
    r=rankfit(d.dropna(subset=['lb','lr2']),['lb','lr2'],inter=(['lb','lr2'],'grpx','phyl')); 
    for x in ['lb','lr2','lb:phyl','lr2:phyl']: print('   joint',x,fmt(out(r,x)))
    a,b=r['nm'].index('lb:phyl'),r['nm'].index('lr2:phyl'); e=r['b'][b]-r['b'][a]; se=np.sqrt(r['C'][a,a]+r['C'][b,b]-2*r['C'][a,b]); c=tdist.ppf(.975,r['df']); print('   crossover (bone shift - voice shift)',f'{e:+.3f} [{e-c*se:+.3f},{e+c*se:+.3f}] p={2*tdist.sf(abs(e/se),r["df"]):.3f}','species',r['species'],'forests',r['forests']); rows.append((l+' crossover','',e,e-c*se,e+c*se,2*tdist.sf(abs(e/se),r['df']),r['species'],r['forests']))
inter(I_,'recordings vs nets'); inter(pd.concat([I_,N_]),'insect-eaters both methods')
print('\nExtra: method check, insect-eaters caught in nets'); 
for x in ['lb','lr2']:
    r=rankfit(N_,[x],minp=2); 
    if r: show('insect-eaters in nets',r,[x])
pd.DataFrame(rows).to_csv(OUT/'decide_groups.csv',index=False)
