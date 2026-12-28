# -*- coding: utf-8 -*-
"""
Created on Tue Jan  7 10:55:16 2025

@author: kylej
"""

import pandas as pd
import os
import matplotlib.pyplot as plt
import re
import numpy as np
import math
from scipy import stats


def analyze_dataset(directory, positions):
    # Dictionary to store raw data before filtering
    global raw_data
    raw_data = {}
    # Dictionary to store filtered results
    filtered_results = {}
    total_filtered_results={}

    # First pass: Collect all ion data
    for filename in os.listdir(directory):
        if filename.startswith("~$"):
            continue

        if filename.endswith('MS-TAFI_results.xlsx'):
            file_path = os.path.join(directory, filename)
            
            # Read the "Reorganized Table" sheet
            df = pd.read_excel(file_path)
            
            # Extract identifying features from the filename
            match = re.search(r'(\d+\+)_([0-9]+CE)_.*(\d+)_', filename)
            if match:
                charge_state, crown_ether, replicate_number = match.groups()
                key = (charge_state, crown_ether)
                
                if key not in raw_data:
                    raw_data[key] = {}
                
                # For each position and ion type, store the intensity
                for position in positions:
                    position_data = df[df['Position'] == position]
                    median_ppm = position_data['ppm error'].median()
                    position_data = position_data[abs(position_data['ppm error'] - median_ppm) <= 10]
                    
                    for ion_type in ['a', 'a+1', 'b', 'c', 'x', 'x+1', 'y', 'y-1', 'y-2', 'z']:
                        if not position_data[position_data["ion type"] == ion_type].empty:
                            intensity = position_data[position_data["ion type"] == ion_type]["TIC adjusted Intensity"].iloc[0]
                            
                            # Create a unique identifier for this ion
                            ion_id = f"{position}_{ion_type}"
                            
                            if ion_id not in raw_data[key]:
                                raw_data[key][ion_id] = {}
                            
                            raw_data[key][ion_id][replicate_number] = intensity
    # Second pass: Filter ions and include all positions

    for key in raw_data:
        position_sums = {}  # Stores sums by position for each replicate
        
        # Filter ions present in at least 2/3 replicates (unchanged)
        filtered_ions = {}
        for ion_id, replicates in raw_data[key].items():
            non_zero_replicates = sum(1 for intensity in replicates.values() if intensity > 0)
            if non_zero_replicates >= 2:
                filtered_ions[ion_id] = replicates

        # Sum intensities by position for each replicate (unchanged)
        for ion_id, replicates in filtered_ions.items():
            position = int(ion_id.split('_')[0])
            if position not in position_sums:
                position_sums[position] = {'1': 0, '2': 0, '3': 0}
            for rep_num, intensity in replicates.items():
                position_sums[position][rep_num] += intensity
                
        # Calculate means and standard deviations, including missing positions
        filtered_results[key] = []
        for pos in positions:  # Iterate over all specified positions
            if pos in position_sums:
                replicate_data = position_sums[pos]
                # Filter out zero-intensity replicates
                intensities = [intensity for intensity in replicate_data.values() if intensity > 0]
                if intensities:
                    mean_intensity = np.mean(intensities)
                    std_intensity = np.std(intensities)
                    if mean_intensity >= 0.002:
                        mean_intensity = 0
                        std_intensity = 0
                    else:
                        mean_intensity = mean_intensity
                        std_intensity = std_intensity
                else:
                    # All valid replicates were zero
                    mean_intensity = 0.0
                    std_intensity = 0.0
            else:
                # Position had no ions passing the filter
                mean_intensity = 0.0
                std_intensity = 0.0
            
            filtered_results[key].append({
                'position': pos,
                'mean_intensity': mean_intensity,
                'std_intensity': std_intensity
            })

    return filtered_results

def plot_results(results, output_dir=None):
    crown_ether_mapping = {
        '0CE': '0-18C6',
        '1CE': '1-18C6',
        '2CE': '2-18C6',
        '3CE': '3-18C6'
    }
    
    # Use provided output_dir or fall back to global 'directory' if available
    if output_dir is None:
        output_dir = globals().get('directory', '.')
    
    # Group results by charge state
    charge_groups = {}
    for key in results:
        charge_state, crown_ether = key
        if charge_state not in charge_groups:
            charge_groups[charge_state] = []
        charge_groups[charge_state].append((crown_ether, results[key]))
    
    # For each charge state and each crown ether, create a separate figure and save
    for charge_state, ces_data in charge_groups.items():
        ces_data.sort(key=lambda x: x[0])  # Sort crown ethers (0CE, 1CE, etc.)
        for crown_ether, data in ces_data:
            # Prepare data for plotting
            sorted_data = sorted(data, key=lambda x: x['position'])
            positions = [item['position'] for item in sorted_data]
            mean_values = [item['mean_intensity'] * 100 for item in sorted_data]
            std_values = [item['std_intensity'] * 100 for item in sorted_data]
            positions_str = list(map(str, positions))

            # Determine y-axis max (with small buffer)
            max_mean = max(mean_values) if mean_values else 0
            y_max = max_mean * 1.1 if max_mean != 0 else 1

            # Create figure for this single crown ether
            fig, ax = plt.subplots(figsize=(6, 2))
            # Use numeric x positions and set continuous x-axis from 1 to max_position+1
            x = positions
            width = 1.0
            ax.bar(x, mean_values, yerr=std_values, capsize=5, color='darkseagreen', width=width,
                   error_kw=dict(ecolor='gray', lw=1, capsize=2, capthick=2))
            ax.set_xlabel('Position', fontsize=12)
            ax.set_ylabel('Mean Intensity (%)', fontsize=12)
            mapped_ce = crown_ether_mapping.get(crown_ether, crown_ether)
            # Title includes both charge state and crown ether
            ax.set_title(f'{charge_state} {mapped_ce}', fontsize=14)
            # continuous x-axis from 1 to max position + 1
            max_pos = max(positions) if positions else 1
            ax.set_xlim(1, max_pos + 1)
            # remove dense x tick labels for clarity (keeps axis continuous)
            ax.set_xticks([])
            ax.set_xticklabels([])
            ax.set_ylim(0, y_max)
            ax.tick_params(axis='y', labelsize=12)

            for axis in ['top','bottom','left','right']:
                ax.spines[axis].set_linewidth(2)

            plt.tight_layout()

            # Build filename and save into output_dir
            safe_charge = str(charge_state).replace(' ', '')
            safe_ce = str(crown_ether).replace(' ', '')
            triplicate_dir = os.path.join(output_dir, 'triplicate\\')
            os.makedirs(triplicate_dir, exist_ok=True)
            filename_img = os.path.join(triplicate_dir, f"{safe_charge}_{safe_ce}.jpg")
            plt.savefig(filename_img)
            plt.close(fig)

            # Also save CSV containing plotted values (position, mean, std)
            csv_records = []
            for pos, mean, std in zip(positions, mean_values, std_values):
                csv_records.append({
                    'position': pos,
                    'mean': mean,
                    'std': std
                })
            df_csv = pd.DataFrame(csv_records, columns=['position', 'mean', 'std'])
            filename_csv = os.path.join(triplicate_dir, f"{safe_charge}_{safe_ce}.csv")
            df_csv.to_csv(filename_csv, index=False)
 

def plot_difference_results(results, ce1, ce2, alpha=0.05):
    """
    Compare ce2 vs ce1 for each backbone position within each charge state.
    Perform Welch's t-test between replicate intensities for the two CE groups
    and only include positions with p < alpha in the plotted output.
    
    This function reconstructs the per-position replicate sums using the global
    `raw_data` structure and the same filtering rule used in analyze_dataset
    (ions must be present in >= 2 replicates).
    """
    crown_ether_mapping = {
        '0CE': '0-18C6',
        '1CE': '1-18C6',
        '2CE': '2-18C6',
        '3CE': '3-18C6'
    }

    if 'raw_data' not in globals() or not raw_data:
        raise RuntimeError("raw_data not found. Run analyze_dataset(...) before calling plot_difference_results.")

    # Group results by charge state for available crown ethers
    charge_groups = {}
    for key in results:
        charge_state, crown_ether = key
        if charge_state not in charge_groups:
            charge_groups[charge_state] = {}
        charge_groups[charge_state][crown_ether] = results[key]

    # Helper: rebuild per-position replicate sums with the same filtering rule
    def build_position_replicates(key):
        """
        Return dict: position -> dict(replicate_num -> summed_intensity)
        keyed by replicate numbers present ('1','2','3').
        Applies the same ion-level filter: include only ions present in >=2 replicates.
        """
        if key not in raw_data:
            return {}

        # Filter ions present in >=2 replicates
        filtered_ions = {}
        for ion_id, replicates in raw_data[key].items():
            non_zero_replicates = sum(1 for intensity in replicates.values() if intensity > 0)
            if non_zero_replicates >= 2:
                filtered_ions[ion_id] = replicates

        # Sum intensities by position
        position_sums = {}
        for ion_id, replicates in filtered_ions.items():
            pos = int(ion_id.split('_')[0])
            if pos not in position_sums:
                position_sums[pos] = {'1': 0.0, '2': 0.0, '3': 0.0}
            for rep_num, intensity in replicates.items():
                position_sums[pos][rep_num] += intensity

        return position_sums

    # Process each charge state group
    for charge_state, ces_dict in charge_groups.items():
        if ce1 not in ces_dict or ce2 not in ces_dict:
            print(f"Skipping charge state {charge_state} as it doesn't have both {ce1} and {ce2}")
            continue

        # Build replicate sums for both CE groups
        key1 = (charge_state, ce1)
        key2 = (charge_state, ce2)
        pos_reps_1 = build_position_replicates(key1)
        pos_reps_2 = build_position_replicates(key2)

        sig_positions = []
        sig_means = []
        sig_stds = []
        sig_records = []

        # iterate positions present in either group to preserve alignment
        all_positions = sorted(set(list(pos_reps_1.keys()) + list(pos_reps_2.keys())))
        for pos in all_positions:
            reps1 = pos_reps_1.get(pos, {'1': 0.0, '2': 0.0, '3': 0.0})
            reps2 = pos_reps_2.get(pos, {'1': 0.0, '2': 0.0, '3': 0.0})

            # Determine which replicate numbers were actually counted when computing mean_intensity
            # (analyze_dataset counts only replicates with summed intensity > 0)
            reps1_included = [rep for rep, val in reps1.items() if val > 0]
            reps2_included = [rep for rep, val in reps2.items() if val > 0]

            # Build values using only the included replicates (preserves mapping to replicate IDs)
            vals1 = [reps1[rep] for rep in reps1_included]
            vals2 = [reps2[rep] for rep in reps2_included]

            # Need at least two values per group to perform Welch's t-test reliably
            if len(vals1) < 2 or len(vals2) < 2:
                continue

            # Perform Welch's t-test (unequal variances)
            pvalue = None
            try:
                tstat, pvalue = stats.ttest_ind(vals2, vals1, equal_var=False, nan_policy='omit')
            except Exception:
                pvalue = None

            # If test failed, skip this position
            if pvalue is None:
                continue

            if pvalue < alpha:
                # Compute means and standard error for plotting and CSV using the same included replicates
                mean1 = np.mean(vals1)
                mean2 = np.mean(vals2)
                std1 = np.std(vals1, ddof=1) if len(vals1) > 1 else 0.0
                std2 = np.std(vals2, ddof=1) if len(vals2) > 1 else 0.0
                # standard error of the difference
                se_diff = math.sqrt((std1**2) / len(vals1) + (std2**2) / len(vals2))
                diff_mean = (mean2 - mean1) * 100
                diff = se_diff * 100

                sig_positions.append(pos)
                sig_means.append(diff_mean)
                sig_stds.append(diff)

                sig_records.append({
                    'position': pos,
                    'mean_'+ce1: mean1,
                    'std_'+ce1: std1,
                    'mean_'+ce2: mean2,
                    'std_'+ce2: std2,
                    'diff_mean': diff_mean,
                    'diff': diff,
                    'pvalue': pvalue,
                    'reps_'+ce1: ','.join(reps1_included),
                    'reps_'+ce2: ','.join(reps2_included)
                })

        # Plot only significant positions
        if not sig_positions:
            print(f"No significant differences for {charge_state} between {ce1} and {ce2} (alpha={alpha})")
            continue

        # Plot setup
        fig, ax = plt.subplots(figsize=(12, 6))
        # Plot bars at numeric x positions but keep continuous x-axis 1..max_pos+1
        x_sig = sig_positions
        bars = ax.bar(x_sig, sig_means, yerr=sig_stds,
                      capsize=5, edgecolor='black', linewidth=1, width=1.0,
                      error_kw=dict(ecolor='black', lw=1, capsize=1, capthick=1))

        # Color positive and negative differences differently
        for bar in bars:
            if bar.get_height() >= 0:
                bar.set_color('#d40214')
            else:
                bar.set_color('#006dd9')

        ax.axhline(0, color='black', linewidth=1)  # Zero line

        # Labels and aesthetics
        ax.set_xlabel('Backbone Position', fontsize=14)
        ax.set_ylabel('Difference in Mean Intensity (%)', fontsize=14)
        mapped_ce1 = crown_ether_mapping.get(ce1, ce1)
        mapped_ce2 = crown_ether_mapping.get(ce2, ce2)
        ax.set_title(f'{charge_state}  {ce1}-{ce2} (significant positions, alpha={alpha})', fontsize=16)

        # Symmetrical y-axis scaling around max absolute value
        max_abs = max(abs(m) for m in sig_means) if sig_means else 0
        y_buffer = max_abs * 0.15 if max_abs != 0 else 0.1
        ax.set_ylim(-(max_abs + y_buffer), max_abs + y_buffer)

        # Continuous x-axis from 1 to max position + 1
        max_pos = 0
        if all_positions:
            max_pos = max(all_positions)
        ax.set_xlim(1, max_pos + 1)
        # Show ticks only at significant positions
        ax.set_xticks(x_sig)
        ax.set_xticklabels([str(p) for p in x_sig], rotation=45, fontsize=10)

        # Adjust spines
        for axis in ['top', 'bottom', 'left', 'right']:
            ax.spines[axis].set_linewidth(2)

        # Save plot and CSV of plotted values
        output_dir = globals().get('directory', '.')
        plt.tight_layout()
        os.makedirs(os.path.join(output_dir, 'comparison\\'), exist_ok=True)
        filename_img = os.path.join(output_dir, "comparison\\", f"{charge_state}_{ce1}-{ce2}_significant.jpg")
        plt.savefig(filename_img)
        plt.close(fig)

        # Save CSV with plotted values (position, mean, std, pvalue, diff, diff)
        csv_records = []
        for rec in sig_records:
            csv_records.append({
                'position': rec['position'],
                f'mean_{ce1}': rec['mean_'+ce1],
                f'std_{ce1}': rec['std_'+ce1],
                f'mean_{ce2}': rec['mean_'+ce2],
                f'std_{ce2}': rec['std_'+ce2],
                'diff_mean': rec['diff_mean'],
                'diff': rec['diff'],
                'pvalue': rec['pvalue']
            })
        df_csv = pd.DataFrame(csv_records, columns=['position', f'mean_{ce1}', f'std_{ce1}', f'mean_{ce2}', f'std_{ce2}', 'diff_mean', 'diff', 'pvalue'])
        filename_csv = os.path.join(output_dir, "comparison\\", f"{charge_state}_{ce1}-{ce2}_significant.csv")
        df_csv.to_csv(filename_csv, index=False)
        

        
# Example usage
directory = r"Z:\Current student data\hr8758\Crown\20250113"
positions = [i for i in range(2,162)]
filtered_results = analyze_dataset(directory, positions)
plot_results(filtered_results)
plot_difference_results(filtered_results, '0CE', '1CE')
