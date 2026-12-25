from common import *
rows=[]; sets={'INSECT (recordings)':(ie,'lb'),'PHYLLOSTOMID (nets)':(ph,'lr')}

for s,(d,main) in sets.items():
    print('\n###',s,'guilds',d.drop_duplicates('taxon_key').guild.value_counts(dropna=False).to_dict()); print('D1 alone')
    for n,x in TR.items():
        r=rankfit(d,[x]); 
        if r: o=out(r,x); rows.append((s,'alone',n,*o,r['species'],r['forests'])); print(f'  {n:14s}',fmt(o),'sp',r['species'],'forests',r['forests'])
    print('D2 main trait with another (same species)')
    for n,x in TR.items():
        if x==main: continue
        a=rankfit(d.dropna(subset=[x,main]),[main]); r=rankfit(d,[main,x])
        if r and a: rows.append((s,'joint main with '+n,main,*out(r,main),r['species'],r['forests'])); print(f'  + {n:14s} main alone',fmt(out(a,main)),'| main joint',fmt(out(r,main)),'| other',fmt(out(r,x)),'sp',r['species'])
    print('D3 with foraging group'); dg=d[d.guild.notna()&(d.guild!='unknown')]; 
    for lab,q,col in [('database guild',dg,'guild')]+([('food group',d,'g')] if main=='lr' else []):
        a=rankfit(q,[main]); r=rankfit(q,[main],fixed=col); print('  ',lab,'alone',fmt(out(a,main)),'| with group',fmt(out(r,main)),'sp',r['species'],r['nm'][1:],np.round(r['b'][1:],2)); rows.append((s,'with '+lab,main,*out(r,main),r['species'],r['forests']))
pd.DataFrame(rows,columns=['set','model','trait','beta','lo','hi','p','species','forests']).to_csv(OUT/'decide_all_traits.csv',index=False)
