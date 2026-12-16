import numpy as np
import pandas as pd
import os
import json
from datetime import datetime
from itertools import product 

# ======================================================================
# Parameter Configuration Section (Grid Search)
# ======================================================================
VAR_BASE_VALUES = [0.1, 0.5, 1.0] 
RHO_X1X2_VALUES = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9] 
RELIABILITY_X1_VALUES = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9] 
RELIABILITY_X2_VALUES = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9] 

MEAN_X1 = 1.2
MEAN_X2 = 1.0

import argparse
_parser = argparse.ArgumentParser(description="Experiment 1 Monte Carlo simulation (Step 1).")
_parser.add_argument("--n_subj", type=int, default=50, help="Sample size per draw (N). Paper: 50, 100, 5000.")
_parser.add_argument("--n_iter", type=int, default=1000, help="Iterations per parameter combination.")
_parser.add_argument("--seed", type=int, default=None, help="Optional random seed (the published runs were unseeded).")
_args = _parser.parse_args()
if _args.seed is not None:
    np.random.seed(_args.seed)
N_SAMPLE_SIZE = _args.n_subj   # Sample size per draw (N)
N_ITERATIONS = _args.n_iter    # Number of iterations per combination
# ======================================================================

MAX_RECORDS_TARGET = 1_000_000 
RECORDS_PER_COMBO = N_ITERATIONS * N_SAMPLE_SIZE 
MAX_COMBOS_PER_FILE = int(MAX_RECORDS_TARGET / RECORDS_PER_COMBO)

if MAX_COMBOS_PER_FILE < 1:
    MAX_COMBOS_PER_FILE = 1

mu = np.array([MEAN_X1, MEAN_X2])
all_factor_values = (VAR_BASE_VALUES, RHO_X1X2_VALUES, RELIABILITY_X1_VALUES, RELIABILITY_X2_VALUES)
all_combinations_raw = list(product(*all_factor_values))

valid_combinations_list = []
combination_id_counter = 0

print("--- Checking constraints and filtering valid population parameter combinations ---")
for combo in all_combinations_raw:
    VAR_BASE, RHO_X1X2, RELIABILITY_X1, RELIABILITY_X2 = combo
    VAR_X1 = VAR_BASE
    VAR_X2 = VAR_BASE
    constraint_limit = np.sqrt(RELIABILITY_X1 * RELIABILITY_X2)
    
    if np.abs(RHO_X1X2) <= constraint_limit:
        combination_id_counter += 1
        full_combo = (VAR_X1, VAR_X2, RHO_X1X2, RELIABILITY_X1, RELIABILITY_X2)
        valid_combinations_list.append((combination_id_counter, full_combo))

num_valid_combinations = len(valid_combinations_list)
N_total_combinations = len(all_combinations_raw)

print(f"Total raw combinations: {N_total_combinations} | Total valid combinations: {num_valid_combinations}")

# ======================================================================
# Granular Checkpoint System (JSON-based)
# ======================================================================
STATE_FILE = "simulation_resume_checkpoint.json"

if os.path.exists(STATE_FILE):
    with open(STATE_FILE, "r", encoding="utf-8") as f:
        checkpoint = json.load(f)
    timestamp = checkpoint["timestamp"]
    last_combo_id = checkpoint["last_completed_combination_id"]
    last_iter = checkpoint["last_completed_iteration"]
    print(f"[Resume Mode] Interruption record detected!")
    print(f"   Resuming progress -> Combination ID: {last_combo_id} | Iteration: {last_iter}")
    print(f"   Resuming from the next iteration automatically.\n")
else:
    timestamp = datetime.now().strftime("%Y%m%d%H%M")
    checkpoint = {
        "timestamp": timestamp,
        "last_completed_combination_id": 0,
        "last_completed_iteration": 0
    }
    with open(STATE_FILE, "w", encoding="utf-8") as f:
        json.dump(checkpoint, f, indent=4)
    last_combo_id = 0
    last_iter = 0
    print(f" [New Task Mode] No checkpoint found. Timestamp: {timestamp}\n")
# ======================================================================

# Calibrate progress counters based on checkpoint history
Total_simulations_run = 0
Total_data_points_generated = 0
for combo_id, _ in valid_combinations_list:
    if combo_id < last_combo_id:
        Total_simulations_run += N_ITERATIONS
        Total_data_points_generated += N_ITERATIONS * N_SAMPLE_SIZE
    elif combo_id == last_combo_id:
        Total_simulations_run += last_iter
        Total_data_points_generated += last_iter * N_SAMPLE_SIZE

num_files = int(np.ceil(num_valid_combinations / MAX_COMBOS_PER_FILE))

# --- Start Batch Execution ---
for i in range(num_files):
    start_index = i * MAX_COMBOS_PER_FILE
    end_index = min((i + 1) * MAX_COMBOS_PER_FILE, num_valid_combinations)
    chunk_combinations = valid_combinations_list[start_index:end_index]
    
    part_number = f"Part_{i+1:02d}"
    raw_data_file_name = f'MCSdata_{timestamp}_{part_number}.csv'
    stats_file_name = f'multivariate_simulation_stats_{timestamp}_{part_number}.csv'
    
    # Check if the entire batch was already completed
    max_combo_in_chunk = max([c[0] for c in chunk_combinations]) if chunk_combinations else 0
    if max_combo_in_chunk < last_combo_id or (max_combo_in_chunk == last_combo_id and last_iter == N_ITERATIONS):
        print(f"Batch {i+1}/{num_files} (Combo IDs: {start_index+1} to {end_index}) already completed. Skipping.")
        continue 
        
    print(f"--- Processing Batch {i+1}/{num_files} (Combo IDs: {start_index+1} to {end_index}) ---")
    
    for combination_id, combo in chunk_combinations:
        # Skip if this combination is already completed
        if combination_id < last_combo_id:
            continue
            
        VAR_X1, VAR_X2, RHO_X1X2, RELIABILITY_X1, RELIABILITY_X2 = combo
        cov_x1x2 = RHO_X1X2 * np.sqrt(VAR_X1 * VAR_X2)
        Sigma = np.array([[VAR_X1, cov_x1x2], [cov_x1x2, VAR_X2]])
        
        population_params = {
            'Combination_ID': combination_id,
            'Population Mean X1': MEAN_X1, 'Population Mean X2': MEAN_X2,
            'Population Var X1': VAR_X1, 'Population Var X2': VAR_X2,
            'Population Corr X1X2': RHO_X1X2,
            'Population Reliability X1': RELIABILITY_X1, 'Population Reliability X2': RELIABILITY_X2,
            'Sample Size N': N_SAMPLE_SIZE
        }
        
        # Determine starting iteration for this combination
        start_iter = 1
        if combination_id == last_combo_id:
            start_iter = last_iter + 1
            if start_iter > N_ITERATIONS:
                continue 
        
        # Fallback: Reset to iteration 1 if checkpoint files are missing
        if start_iter > 1 and (not os.path.exists(raw_data_file_name) or not os.path.exists(stats_file_name)):
            print(f"Warning: Checkpoint data files not found. Resetting to iteration 1 for Combo {combination_id}.")
            start_iter = 1

        for iteration in range(start_iter, N_ITERATIONS + 1):
            Total_simulations_run += 1
            Total_data_points_generated += N_SAMPLE_SIZE
            
            # Step A: Bivariate normal sampling
            sample_data = np.random.multivariate_normal(mean=mu, cov=Sigma, size=N_SAMPLE_SIZE)
            df_sample = pd.DataFrame(sample_data, columns=['X1', 'X2'])
            df_sample['Combination_ID'] = combination_id
            df_sample['Iteration'] = iteration
            
            # Stream 1: Append raw data to CSV
            raw_exists = os.path.exists(raw_data_file_name)
            df_sample.to_csv(raw_data_file_name, index=False, mode='a', header=not raw_exists, encoding='utf-8')
            
            # Step B: Calculate sample statistics
            sample_var_x1 = df_sample['X1'].var(ddof=1)
            sample_var_x2 = df_sample['X2'].var(ddof=1)
            sample_std_x1 = np.sqrt(sample_var_x1)
            sample_std_x2 = np.sqrt(sample_var_x2)
            
            corr_matrix = df_sample[['X1', 'X2']].corr()
            sample_corr_x1x2 = corr_matrix.iloc[0, 1] if not corr_matrix.empty and len(corr_matrix) > 1 else np.nan

            # Step C: Compute rhoU and rhoD metrics
            denominator_U = 1 - sample_corr_x1x2**2
            if np.isclose(denominator_U, 0) or np.isnan(sample_corr_x1x2):
                rhoU = np.nan
            else:
                numerator_U = RELIABILITY_X1 + RELIABILITY_X2 * sample_corr_x1x2**2 - 2 * sample_corr_x1x2**2 
                rhoU = numerator_U / denominator_U

            denominator_D = sample_var_x1 + sample_var_x2 - 2 * sample_std_x1 * sample_std_x2 * sample_corr_x1x2
            if np.isclose(denominator_D, 0) or np.isnan(sample_corr_x1x2):
                rhoD = np.nan
            else:
                numerator_D_original = sample_var_x1 * RELIABILITY_X1 + sample_var_x2 * RELIABILITY_X2 - 2 * sample_std_x1 * sample_std_x2 * sample_corr_x1x2
                rhoD = numerator_D_original / denominator_D

            # Step D: Package statistical results
            stats_dict = population_params.copy() 
            stats_dict.update({
                'Iteration': iteration,
                'Sample Mean X1': df_sample['X1'].mean(),
                'Sample Mean X2': df_sample['X2'].mean(),
                'Sample Var X1 (Sample)': sample_var_x1,
                'Sample Var X2 (Sample)': sample_var_x2,
                'Sample Corr (X1, X2)': sample_corr_x1x2,
                'rhoU': rhoU, 'rhoD': rhoD
            })
            
            # Stream 2: Append summary stats to CSV
            df_stats_single = pd.DataFrame([stats_dict])
            stats_exists = os.path.exists(stats_file_name)
            df_stats_single.to_csv(stats_file_name, index=False, mode='a', header=not stats_exists, encoding='utf-8')
            
            # Update JSON checkpoint
            checkpoint["last_completed_combination_id"] = combination_id
            checkpoint["last_completed_iteration"] = iteration
            with open(STATE_FILE, "w", encoding="utf-8") as f:
                json.dump(checkpoint, f)

        print(f"   Combo ID {combination_id:03d}: All {N_ITERATIONS} iterations saved successfully.")

# ======================================================================
# Cleanup on Successful Completion
# ======================================================================
if os.path.exists(STATE_FILE):
    os.remove(STATE_FILE)
    print(f"\n [Cleanup] Simulation completed successfully! Checkpoint file removed.")

print("\n==================================================")
print("            Monte Carlo Simulation Finished            ")
print("==================================================")
print(f"Total valid parameter combinations: {num_valid_combinations}")
print(f"Total iterations executed: {Total_simulations_run:,}")
print(f"Total raw data points generated: {Total_data_points_generated:,}")
print("==================================================")