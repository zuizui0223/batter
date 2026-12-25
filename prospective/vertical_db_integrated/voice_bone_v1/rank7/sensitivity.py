from thermal import *
def main():
 jobs=[(mode,'main','omit:'+f,r) for mode in ['seven','macro'] for f in (g.index if mode=='seven' else E.index) for r in sorted(blocks(E,'main').unique())]
 with Pool(4) as pool:res=pool.map(task,jobs)
 a=pd.concat(res,ignore_index=True)
 rows=[]
 for (m,c),h in a[a.stable].groupby(['model','case']):
  w=weight(h)
  rows.append([m,c[5:],h.region.nunique(),len(h),w@(h.beta/h.sd),w@h.plushit,w@h.gain,w@(h.fixed-h.pluserr)])
 v=pd.DataFrame(rows,columns='model omitted regions rows slope direction gain vs_fixed'.split())
 print(v.round(3).to_string(index=False))
 v.to_csv('thermal_delete.csv',index=False)
if __name__=='__main__':main()
