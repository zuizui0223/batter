"""Same effect, harder conditions. Uses effect() from run.py."""
src=open(__file__.replace('robust.py','run.py')).read().split("R=[]; add=")[0]; exec(src); N=1999
ie,ph=cm.ie,cm.ph; ca=cm.ca[~cm.ca.landscape_id.isin(['Tolima'])]; EU=['Aargau','Apennines','Bavarian','Belarus','Limousin','Thayatal']; O=[]
def go(s,l,d,x,**k):
    r=effect(d,x,l,s,**k)
    if r: r.pop('forest_rho'); O.append(r)
for s,d,x in(('声(虫食い・録音)',ie,'lb'),('骨(ヘラコウモリ科)',ph,'lr'),('骨(捕獲された全種)',ca,'lr')):
    go(s,'基準',d,x); go(s,'10記録以上だけ',d[(d.n>=10)|d.n.isna()],x); go(s,'1森林6種以上だけ',d,x,minn=6); go(s,'追加2森林(Limousin・Belarus)なし',d[~d.landscape_id.isin(['Limousin','Belarus'])],x)
    # body mass removed from the trait on ranks inside the species set
    sp=d.drop_duplicates('taxon_key').taxon_key; q=SP.loc[sp,[x,'mass']].dropna(); a=C(rankdata(q[x])[None])[0]; b=C(rankdata(q.mass)[None])[0]; SP['_r']=np.nan; SP.loc[q.index,'_r']=a-(a@b)*b; go(s,'体重の影響を除く',d,'_r')
    gm=d.assign(g_=d.taxon_key.str.split('_').str[0]); w=[]
    for g in gm.g_.unique():
        r=effect(gm[gm.g_!=g],x,g,s) if False else None
    if s.startswith('声'):
        go(s,'欧州6森林',d[d.landscape_id.isin(EU)],x); go(s,'南米3森林',d[~d.landscape_id.isin(EU)],x); go(s,'Myotis属を除く',d[~d.taxon_key.str.startswith('myotis_')],x); go(s,'空中で採餌する種だけ',d[d.guild=='aerial'],x)
    else:
        go(s,'Artibeus・Carolliaを除く',d[~d.taxon_key.str.contains('^(?:artibeus|carollia|dermanura)_')],x); go(s,'果実食だけ',d[d.guild=='fruit'],x); go(s,'果実食以外',d[d.guild!='fruit'],x)
        src_=d.taxon_key.map(SP.rsrc); print(s,src_.drop_duplicates().tolist(),d.drop_duplicates('taxon_key').taxon_key.map(SP.rsrc).value_counts().to_dict())
        top=d.taxon_key.map(SP.rsrc).value_counts().index[0]; 
        for t_ in d.drop_duplicates('taxon_key').taxon_key.map(SP.rsrc).value_counts().index[:3]: go(s,f'指の測定元 {t_} だけ',d[d.taxon_key.map(SP.rsrc)==t_],x)
    if s=='骨(捕獲された全種)': go(s,'ヘラコウモリ科以外',d[d.fam!='Phyllostomidae'],x); AM=['Makiling','Palanan','Polillo_Sibulan','Tai']; go(s,'新熱帯だけ',d[~d.landscape_id.isin(AM)],x); go(s,'アジア・アフリカ',d[d.landscape_id.isin(AM)],x)
O=pd.DataFrame(O); O.to_csv(H/'results/robustness.csv',index=False); print(O[['block','name','rho','lo','hi','forests','positive','species','p_shuffle','p_tree']].round(3).to_string())
