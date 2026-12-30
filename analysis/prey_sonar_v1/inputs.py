import pandas as pd,numpy as np
D,P,S,I=[pd.read_csv(x+'.csv',encoding='latin1') for x in ['DataSources','PlotData','SampleData','InsectAbundanceBiomassData']]
if __name__=='__main__':
 u=I[I.Stratum=='Air'].groupby('DataSource_ID').Plot_ID.nunique()
 for a,n in u.items():
  v=S[S.DataSource_ID==a].iloc[0]
  print(a,n,D[D.DataSource_ID==a].iloc[0].NationState,v.SamplingMethod,v.GroupInData,v.Metric)
