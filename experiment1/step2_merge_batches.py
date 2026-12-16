import pandas as pd
import os
import glob
from datetime import datetime

# ======================================================================
# PARAMETER CONFIGURATION # ======================================================================
DATA_FOLDER = "multivariate_simulation_stats"
FILE_PATTERN = os.path.join(DATA_FOLDER, "multivariate_simulation_stats_*.csv") 
BATCH_SIZE = 20 
COMBINATION_ID_COLUMN = 'Combination_ID' 
# ======================================================================


def merge_files_in_batches_with_global_id(file_pattern, data_folder, batch_size, id_column):
    """
    Searches for all matching CSV files in the specified folder, reads them in batches,
    assigns a globally continuous sequential ID to the specified ID column, and
    outputs the result into multiple merged files.
    """
    
    if not os.path.isdir(data_folder):
        print(f"Error: Could not find folder '{data_folder}'. Please ensure it is in the same directory as this script.")
        return

    all_file_paths = glob.glob(file_pattern)
    
    if not all_file_paths:
        print(f"Error: No matching files found in the folder '{data_folder}' for pattern {os.path.basename(file_pattern)}.")
        return

    all_file_paths.sort()
    
    total_files = len(all_file_paths)
    print(f"Successfully found {total_files} files. Merging will proceed in batches of up to {batch_size} files.")
    
    global_id_counter = 0
    processed_count = 0
    batch_num = 1
    
    # ------------------------------------------------------------------
    # LOOP AND PROCESS ALL FILES IN BATCHES     # ------------------------------------------------------------------
    while processed_count < total_files:
        start_index = processed_count
        end_index = min(processed_count + batch_size, total_files)
        
        current_batch_paths = all_file_paths[start_index:end_index]
        current_batch_count_planned = len(current_batch_paths)

        print(f"\n--- Starting Batch {batch_num} (Planned Files: {current_batch_count_planned}) ---")
        
        df_list = []
        file_id_in_batch = 0
        files_successfully_read = 0
        
        # 2. Read, label, and concatenate files in the current batch
        for file_path in current_batch_paths:
            file_id_in_batch += 1 
            
            try:
                df_single = pd.read_csv(file_path)
                
                # --- Core Step: Generate Global Sequential ID ---
                row_count = len(df_single)
                
                new_ids = range(global_id_counter + 1, global_id_counter + row_count + 1)
                
                df_single[id_column] = list(new_ids)
                
                global_id_counter += row_count 
                
                # --- Original Labeling ---
                df_single['Source_File_ID'] = file_id_in_batch 
                df_single['Source_File_Name'] = os.path.basename(file_path)
                
                df_list.append(df_single)
                files_successfully_read += 1
                
            except Exception as e:
                print(f"   - CRITICAL WARNING: File read failed! {os.path.basename(file_path)} skipped. Error: {e}")
        
        if not df_list:
            print(f"Warning: All files in Batch {batch_num} failed to load or were empty. Skipping merge for this batch.")
            processed_count = end_index 
            batch_num += 1
            continue
            
        # 3. Concatenate all DataFrames vertically
        try:
            df_merged = pd.concat(df_list, ignore_index=True)
        except Exception as e:
            print(f"Error: An error occurred while merging Batch {batch_num} files. Please check for consistent file structure. Error: {e}")
            processed_count = end_index 
            batch_num += 1
            continue

        print(f"Batch {batch_num} files merged, total records: {len(df_merged)}")
        print(f"   - Files Successfully Merged: {files_successfully_read} / {current_batch_count_planned}")
        print(f"   - {id_column} Range: {df_merged[id_column].min()} to {df_merged[id_column].max()}")

        # 4. Save results
        batch_str = str(batch_num).zfill(2)
        output_filename = f'multivariate_simulation_merged_Batch_{batch_str}_{datetime.now().strftime("%Y%m%d%H%M")}.csv'
        
        df_merged.to_csv(output_filename, index=False)
        print(f"Complete merged result saved to file: {os.path.abspath(output_filename)}")
        
        # Prepare for the next loop iteration
        processed_count = end_index
        batch_num += 1


# Execute the batch merge
merge_files_in_batches_with_global_id(
    FILE_PATTERN, 
    DATA_FOLDER, 
    BATCH_SIZE, 
    COMBINATION_ID_COLUMN
)