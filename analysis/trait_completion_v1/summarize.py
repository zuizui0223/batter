from pathlib import Path
import pandas as pd
O=Path(__file__).resolve().parent
for f in ['coverage','effects','environment_coverage','environment_effects','holdout_summary','environment_holdout_summary','phylo_sensitivity','source_sensitivity','holdout','environment_holdout']:
    pd.concat([pd.read_csv(O/t/(f+'.csv')).assign(tier=t) for t in ['direct','context']],ignore_index=True).to_csv(O/(f+'.csv'),index=False)
