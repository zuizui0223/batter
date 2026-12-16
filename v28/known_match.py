"""Post-hoc matching of known.py rows across training and testing count thresholds."""
import pandas as pd
from known import out, pair, scores

def main():
    d=pd.read_csv(out/'known_predictions.csv')
    rows=[]
    for n in [2,1]:
        y=d[(d.others>=n)&(d.ratio<=1.05)]
        a=y[y.cutoff==5]
        b=y[y.cutoff==10]
        target=a.merge(b[pair+['panel','forest']],on=pair+['panel','forest'],validate='1:1')
        assert len(target)==len(b)
        for name,t in [('full_5',a),('test10_only',a[a.min_n>=10]),
                       ('common_test_train5',target),('common_test_train10',b)]:
            for v in ['gap','vote']:
                rows.append([name,n,v,*scores(t,v)])
    cols=('scenario min_other_forests method taxa forests dyads records '
          'R_forest alt_forest gain_forest R_dyad alt_dyad gain_dyad fixes losses '
          'wrong_to_tie correct_to_tie improved_forests worse_forests min_eval_drop max_eval_drop')
    df=pd.DataFrame(rows,columns=cols.split())
    df.to_csv(out/'known_match.csv',index=False)
    print(df.query('min_other_forests==2 and method=="gap"').round(4).to_string(index=False))

if __name__=='__main__':
    main()
