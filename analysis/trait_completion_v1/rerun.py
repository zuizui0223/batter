from pathlib import Path
import sys
O=Path(__file__).resolve().parent
P=O.parent/'niche_three_traits_v1/run.py'
s=P.read_text()
s=s.replace("O=Path(__file__).resolve().parent; R=O.parents[1]; DB=R/'database/tables'","O=Path(__file__).resolve().parent; R=O.parents[1]; DB=R/'database/tables'; O=Path(TARGET); O.mkdir(exist_ok=True)")
s=s.replace("O.parent/","(R/'analysis')/")
s=s.replace("M=U[F].dropna().mean();SD=U[F].dropna().std();U[F]=(U[F]-M)/SD","U=np.log(pd.read_csv(TRAITS,index_col=0)); scale=pd.read_csv(R/'analysis/niche_three_traits_v1/scaling.csv',index_col=0); M=scale.mean_log; SD=scale.sd_log; U[F]=(U[F]-M)/SD; U.loc[S.family.reindex(U.index).eq('Pteropodidae'),['peak','band']]=np.nan")
assert 'TRAITS,index_col' in s
for tier in sys.argv[1:] or ['direct','context']:
    exec(compile(s,str(P),'exec'),dict(__file__=str(P),TARGET=str(O/tier),TRAITS=str(O/(tier+'_traits.csv'))))
