from pathlib import Path
exec(Path('fit.py').read_text().split('forests=fit(')[0])
ff=fit('aerial_test',panel='aerial',perm=1999)
fit('aerial_freq',panel='aerial',extra=['voice_low'])
for j in ff:fit('aerial_drop',panel='aerial',omit=j)
d=pd.DataFrame(results)
d.to_csv('aerial.csv',index=False)
print(d.query("term=='short' and metric in ['run','conditional']").round(4).to_string(index=False))
