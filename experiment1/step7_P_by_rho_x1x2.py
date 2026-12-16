"""
Step 7 (Supplementary Table 7): P(rho_res > rho_dif) for every admissible cell
defined by rho(x1), rho(x2) and the population correlation rho_x1x2.

Run in the same folder as step3 (needs `multivariate_simulation_merged/`).
Outputs:
  Supp7_long_<timestamp>.csv      one row per (rho_x2, rho_x1, rho_x1x2)
  Supp7_PanelA_<timestamp>.csv    rho(x2) = .1-.4   (rows: rho_x1x2 x rho_x1)
  Supp7_PanelB_<timestamp>.csv    rho(x2) = .5-.9
Rows blank in the paper = combinations outside the CTT admissibility bound
(they never appear in the data).
"""
import glob, os
from datetime import datetime
import pandas as pd

FILES = glob.glob(os.path.join("multivariate_simulation_merged",
                               "multivariate_simulation_merged_Batch_*.csv"))
COLS = ['Combination_ID', 'Population Reliability X1', 'Population Reliability X2',
        'Population Corr X1X2', 'rhoU', 'rhoD']
KEY = ['Population Reliability X2', 'Population Reliability X1', 'Population Corr X1X2']
if not FILES:
    raise SystemExit("No merged batch files found in multivariate_simulation_merged/")

parts = []
for f in sorted(FILES):
    d = pd.read_csv(f, usecols=COLS)
    d = d.dropna(subset=['rhoU', 'rhoD'])
    d['win'] = d['rhoU'] > d['rhoD']
    # sum and count so that cells split across batch files are combined exactly
    parts.append(d.groupby(KEY).agg(wins=('win', 'sum'), n=('win', 'size')).reset_index())
g = pd.concat(parts).groupby(KEY).sum().reset_index()
g['P_rhoRes_gt_rhoDif'] = (g['wins'] / g['n']).round(4)
for c in KEY:
    g[c] = g[c].round(1)

ts = datetime.now().strftime("%Y%m%d_%H%M")
g.to_csv(f"Supp7_long_{ts}.csv", index=False)
for name, lo, hi in (("PanelA", .1, .4), ("PanelB", .5, .9)):
    p = g[(g[KEY[0]] >= lo - 1e-9) & (g[KEY[0]] <= hi + 1e-9)]
    wide = p.pivot_table(index=[KEY[2], KEY[1]], columns=KEY[0],
                         values='P_rhoRes_gt_rhoDif')
    wide.to_csv(f"Supp7_{name}_{ts}.csv")
print(f"Done: {len(g)} cells; files Supp7_*_{ts}.csv")
