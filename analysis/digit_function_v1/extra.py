exec(open('digits.py').read().split('for y in [')[0])
w=z.dropna(subset='capture')
for group,d in [('all',w),('audit',w[w.digit_basis=='audited_complete_total'])]:
 for trait in ['III','V','ratio','finger']:
  fit(d,'capture',group+'_'+trait,['FA','mass','voice_low',trait])
 fit(d,'capture',group+'_full',['FA','mass','voice_low','aspect','loading','III','V'])
f=pd.DataFrame(out,columns='axis model n tree term b p'.split()).groupby(['model','n','term'])[['b','p']].median().reset_index()
f.to_csv('extra.csv',index=False)
print(f[f.term.isin(['III','V','ratio','finger'])].to_string(index=False))
