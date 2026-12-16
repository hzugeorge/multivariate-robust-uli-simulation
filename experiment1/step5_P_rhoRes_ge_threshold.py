# -*- coding: utf-8 -*-
"""
Analyzer for P(rho >= threshold); produces two tables in one run (compatible with pandas 2.1+):
1. The full 9 x 9 x 9 table (rho(x1) x rho(x2) x rho_x1x2; appendix)
2. The 9 x 9 table averaged over rho_x1x2 (Table 4 in the manuscript draft)
The grand means of the two tables are identical.

"""

import pandas as pd
import numpy as np
import os
import glob
from datetime import datetime

# ======================================================================
# Parameters (edit only these lines)
# ======================================================================
MERGED_FOLDER = "multivariate_simulation_merged"
FILE_PATTERN = os.path.join(MERGED_FOLDER, "multivariate_simulation_merged_Batch_*.csv")

ANALYSIS_TARGET = "rhoU"        # "rhoU" (residual score) or "rhoD" (difference score)
THRESHOLD = 0.7

COL_RHO_X1    = 'Population Reliability X1'
COL_RHO_X2    = 'Population Reliability X2'
COL_CORR_X1X2 = 'Population Corr X1X2'
# ======================================================================


def analyze_batch(filepath):
    try:
        df = pd.read_csv(filepath)
    except:
        return None
    df.columns = df.columns.str.strip()

    req = ['Combination_ID', ANALYSIS_TARGET, COL_RHO_X1, COL_RHO_X2, COL_CORR_X1X2]
    if not all(c in df.columns for c in req):
        return None

    df = df.dropna(subset=[ANALYSIS_TARGET])
    df['hit'] = (df[ANALYSIS_TARGET] >= THRESHOLD).astype(float)

    grouped = df.groupby(['Combination_ID', COL_RHO_X1, COL_RHO_X2, COL_CORR_X1X2])['hit'].mean()
    return grouped.reset_index(name='prob')


# ====================== Main program ======================
files = sorted(glob.glob(FILE_PATTERN))
if not files:
    raise FileNotFoundError(f"No files found: {FILE_PATTERN}")

print(f"Found {len(files)} batch files; analysing P({ANALYSIS_TARGET} >= {THRESHOLD}) ...\n")
all_data = []

for i, f in enumerate(files, 1):
    print(f"   [{i:>3}/{len(files)}] {os.path.basename(f)}")
    tmp = analyze_batch(f)
    if tmp is not None:
        all_data.append(tmp)

if not all_data:
    raise ValueError("No valid data")

data = pd.concat(all_data, ignore_index=True)

# ====================== 1. Full 9 x 9 x 9 table ======================
pivot_full = pd.pivot_table(
    data,
    values='prob',
    index=COL_RHO_X1,
    columns=[COL_RHO_X2, COL_CORR_X1X2],
    aggfunc='mean'
)

# Force all 81 columns to be present
levels = np.round(np.linspace(0.1, 0.9, 9), 1)
full_cols = pd.MultiIndex.from_product([levels, levels], names=['Rho_X2', 'Rho_X1X2'])
pivot_full = pivot_full.reindex(columns=full_cols)

# Exact grand mean
data_grid = pivot_full.copy()
total_sum_full = data_grid.sum().sum(skipna=True)
n_cells_full   = data_grid.count().sum()
grand_mean = total_sum_full / n_cells_full if n_cells_full > 0 else np.nan

# Row Sum / Mean
data_grid[('Sum',  '')] = data_grid.sum(axis=1, skipna=True)
data_grid[('Mean', '')] = data_grid.mean(axis=1, skipna=True)

# Col Sum / Mean
col_sum  = data_grid.iloc[:, :81].sum(axis=0, skipna=True)
col_mean = data_grid.iloc[:, :81].mean(axis=0, skipna=True)

sum_row  = col_sum.copy()
mean_row = col_mean.copy()
sum_row.name  = 'Sum'
mean_row.name = 'Mean'
sum_row[('Sum',  '')] = data_grid[('Sum', '')].sum()
sum_row[('Mean', '')] = data_grid[('Mean', '')].sum()
mean_row[('Sum',  '')] = grand_mean
mean_row[('Mean', '')] = grand_mean

final_full = pd.concat([data_grid, pd.DataFrame([sum_row, mean_row])])
final_full.columns.names = ['Rho_X2', 'Rho_X1X2']
final_full.index.name = 'Rho_X1'

# Sort
data_part = final_full.iloc[:-2].copy()
data_part.index = pd.to_numeric(data_part.index)
data_part = data_part.sort_index().sort_index(axis=1, level=0)
final_full = pd.concat([data_part, final_full.iloc[-2:]])


# ====================== 2. 9 x 9 table averaged over rho_x1x2 ======================
# Method: reset the index -> groupby -> pivot (avoids the pandas 2.1+ stack pitfall)
temp = data_grid.iloc[:, :81].copy()  # keep the 81 data columns only

# Turn the MultiIndex columns into ordinary columns
temp = temp.stack(['Rho_X2', 'Rho_X1X2'])  # newer pandas: future_stack=True avoids the warning
temp = temp.reset_index()
temp.columns = ['Rho_X1', 'Rho_X2', 'Rho_X1X2', 'value']

# Average over Rho_X1X2
table_9x9 = temp.groupby(['Rho_X1', 'Rho_X2'])['value'].mean().unstack('Rho_X2')

# Fill in 0.1-0.9
table_9x9 = table_9x9.reindex(index=levels, columns=levels)

# Add totals
table_9x9['Row_Mean'] = table_9x9.mean(axis=1, skipna=True)
table_9x9.loc['Col_Mean'] = table_9x9.mean(axis=0, skipna=True)
table_9x9.loc['Col_Mean', 'Row_Mean'] = grand_mean

table_9x9.columns.name = 'Rho_X2'
table_9x9.index.name   = 'Rho_X1'
table_9x9 = table_9x9.round(4)


# ====================== Output ======================
timestamp = datetime.now().strftime("%Y%m%d_%H%M")

print("\n" + "="*120)
print(f"Done. P({ANALYSIS_TARGET} >= {THRESHOLD})")
print(f"Conditions included: {int(n_cells_full)} / 729")
print(f"Grand Mean = {grand_mean:.6f}  (identical for both tables)")
print("="*120)

# Full table
print("\n1. Full 9 x 9 x 9 table (appendix)")
print(final_full.to_string(float_format=lambda x: "" if pd.isna(x) else f"{x:.4f}"))
file1 = f"1_Full729_P_{ANALYSIS_TARGET}_GE_{THRESHOLD}_{timestamp}.csv"
final_full.to_csv(file1, float_format='%.6f')

# 9 x 9 table
print("\n\n2. Condensed 9 x 9 averaged table")
print(table_9x9.to_string(float_format=lambda x: "" if pd.isna(x) else f"{x:.4f}"))
file2 = f"2_Table9x9_P_{ANALYSIS_TARGET}_GE_{THRESHOLD}_{timestamp}.csv"
table_9x9.to_csv(file2, float_format='%.4f')

print(f"\nFull table saved -> {os.path.abspath(file1)}")
print(f"9 x 9 table saved -> {os.path.abspath(file2)}")
print("\nBoth tables saved.")