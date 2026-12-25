"""python3 two_forests.py : La Selva and Tiputini capture heights, never used in the synthesis"""
exec(open('new_tests.py').read().split("# B\n")[0].replace("pooled(FH","0 and pooled(FH").replace("pooled([(f,g.groupby('k').rc.mean())","0 and pooled([(f,g.groupby('k').rc.mean())")); O=[]
CH=[(f,g.groupby('k').rc.mean()) for f,g in I.groupby('forest')]
pooled(CH,pos,'capture height and position in other forests'); pooled(CH,B3,'capture height and bone'); pooled(CH,B4,'capture height and bone, all finger levels'); pooled(CH,tf,'capture height and tree-fruit share'); pooled(CH,X.mass,'capture height and mass'); pooled(CH,resid(B3,X.mass),'capture height and bone, mass removed'); pooled(CH,resid(pos,X.mass),'capture height and position elsewhere, mass removed'); pooled(CH,X.voice,'capture height and narrow band')
O=pd.DataFrame(O); O.to_csv('results/two_forests.csv',index=False); print(O.drop(columns='main').round(3).to_string())
g=X.guild
for f,h in CH: a=h[[k for k in h.index if g.get(k)=='fruit']]; b=h[[k for k in h.index if g.get(k)=='animal_glean' or k.split('_')[0] in('micronycteris','lophostoma','tonatia','trachops','mimon')]]; low=a[a.index.str.startswith(('carollia','rhinophylla'))]; print(f,'fruit',len(a),round(a.mean(),2),'gleaners',len(b),round(b.mean(),2),'| Carollia etc',len(low),round(low.mean(),2),'other fruit',round(a.drop(low.index).mean(),2))
