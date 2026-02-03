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


# Ion-type category mapping and colors
ION_CATEGORY_MAP = {
    'a': 'a/x', 'a+1': 'a/x', 'x': 'a/x', 'x+1': 'a/x',
    'b': 'b/y', 'y': 'b/y', 'y-1': 'b/y', 'y-2': 'b/y',
    'c': 'c/z', 'z': 'c/z'
}
CATEGORY_COLORS = {
    'a/x': "#B4D496",
    'b/y': "#A0BEEE",
    'c/z': "#FF8A8A"
}
CATEGORIES = ['a/x', 'b/y', 'c/z']


def analyze_dataset(directory, positions):
    # Dictionary to store raw data before filtering
    global raw_data
    raw_data = {}
    # Dictionary to store filtered results
    filtered_results = {}
    total_filtered_results = {}

    # First pass: Collect all ion data into nested structure:
    # raw_data[(charge_state, crown_ether)][position][category][replicate] = summed intensity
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

                # For each position and ion type, accumulate the intensity into the category sum
                for position in positions:
                    position_data = df
                    # median_ppm = position_data['ppm error'].median()
                    # position_data = position_data[abs(position_data['ppm error'] - median_ppm) <= 10]

                    # Ensure position container exists
                    if position not in raw_data[key]:
                        raw_data[key][position] = {}

                    for ion_type in ['a', 'a+1', 'b', 'c', 'x', 'x+1', 'y', 'y-1', 'y-2', 'z']:
                        category = ION_CATEGORY_MAP.get(ion_type)
                        if category is None:
                            continue

                        matching = position_data[position_data["ion type"] == ion_type]
                        if matching.empty:
                            continue

                        intensity = matching["TIC adjusted Intensity"].iloc[0]
                        # Ensure category container and replicate key exist and accumulate
                        if category not in raw_data[key][position]:
                            raw_data[key][position][category] = {'1': 0.0, '2': 0.0, '3': 0.0}
                        raw_data[key][position][category][replicate_number] += float(intensity)

    # Second pass: For each (charge_state, CE) produce filtered results per position and per category.
    for key in raw_data:
        # filtered_results[key] will be a list of dicts with position, ion_type (category), mean_intensity, std_intensity
        filtered_results[key] = []

        for pos in positions:
            # For each category ensure we produce an entry (zeros if absent or filtered out)
            for category in CATEGORIES:
                # Get replicate sums for this position/category (defaults to zeros)
                if pos in raw_data[key] and category in raw_data[key][pos]:
                    replicate_sums = raw_data[key][pos][category]
                else:
                    replicate_sums = {'1': 0.0, '2': 0.0, '3': 0.0}

                # Apply the >=2 non-zero replicate filter per category
                non_zero_replicates = sum(1 for v in replicate_sums.values() if v > 0)
                if non_zero_replicates >= 2:
                    # Build list of positive replicate values (same semantics as previous code)
                    intensities = [v for v in replicate_sums.values() if v > 0]
                    if intensities:
                        mean_intensity = np.mean(intensities)
                        # use population std as before (original used np.std without ddof)
                        std_intensity = np.std(intensities)
                        # preserve the prior threshold behavior (unchanged)
                        if mean_intensity >= 0.002:
                            mean_intensity = 0
                            std_intensity = 0
                    else:
                        mean_intensity = 0.0
                        std_intensity = 0.0
                else:
                    # Position/category had no ions passing the filter
                    mean_intensity = 0.0
                    std_intensity = 0.0

                filtered_results[key].append({
                    'position': pos,
                    'ion_type': category,
                    'mean_intensity': mean_intensity,
                    'std_intensity': std_intensity
                })

    return filtered_results

def plot_difference_results(results, alpha=0.05):
    """
    Compare charge state 1 and 2, use data without crown ether.

    This function reconstructs the per-position replicate sums using the global
    `raw_data` structure and the same filtering rule used in analyze_dataset
    (category must be present in >= 2 replicates at that position).
    """

    if 'raw_data' not in globals() or not raw_data:
        raise RuntimeError("raw_data not found. Run analyze_dataset(...) before calling plot_difference_results.")

    # Group results by charge state for available crown ethers
    charge_groups = {}
    for key in results:
        charge_state, crown_ether = key
        if charge_state not in charge_groups and crown_ether == '0CE':
            charge_groups[charge_state] = {}
        charge_groups[charge_state] = results[key]

    # Helper: rebuild per-position replicate sums for a specific category (applies the >=2 replicate filter)
    def build_position_replicates_for_category(key, category):
        """
        Return dict: position -> dict(replicate_num -> summed_intensity)
        Only includes positions where that category had non-zero in >=2 replicates.
        """
        if key not in raw_data:
            return {}

        position_sums = {}
        for pos, cat_dict in raw_data[key].items():
            if category not in cat_dict:
                continue
            rep_dict = cat_dict[category]
            non_zero_replicates = sum(1 for v in rep_dict.values() if v > 0)
            if non_zero_replicates >= 2:
                # copy the replicate sums
                position_sums[pos] = {'1': float(rep_dict.get('1', 0.0)),
                                       '2': float(rep_dict.get('2', 0.0)),
                                       '3': float(rep_dict.get('3', 0.0))}
        return position_sums

    # Process each charge state group and create combined stacked difference plot/CSV
    for charge_state1 in charge_groups.keys():
        for charge_state2 in charge_groups.keys():
            key1 = (charge_state1, '0CE')
            key2 = (charge_state2, '0CE')
        # collect significant records across categories
            all_sig_map = {}  # (category) -> list of records
            for category in CATEGORIES:
                pos_reps_1 = build_position_replicates_for_category(key1, category)
                pos_reps_2 = build_position_replicates_for_category(key2, category)

                sig_records = []
                all_positions = sorted(set(list(pos_reps_1.keys()) + list(pos_reps_2.keys())))
                for pos in all_positions:
                    reps1 = pos_reps_1.get(pos, {'1': 0.0, '2': 0.0, '3': 0.0})
                    reps2 = pos_reps_2.get(pos, {'1': 0.0, '2': 0.0, '3': 0.0})

                    reps1_included = [rep for rep, val in reps1.items() if val > 0]
                    reps2_included = [rep for rep, val in reps2.items() if val > 0]

                    vals1 = [reps1[rep] for rep in reps1_included]
                    vals2 = [reps2[rep] for rep in reps2_included]

                    if len(vals1) < 2 or len(vals2) < 2:
                        continue

                    try:
                        tstat, pvalue = stats.ttest_ind(vals2, vals1, equal_var=False, nan_policy='omit')
                    except Exception:
                        continue

                    if pvalue < alpha:
                        mean1 = np.mean(vals1)
                        mean2 = np.mean(vals2)
                        std1 = np.std(vals1, ddof=1) if len(vals1) > 1 else 0.0
                        std2 = np.std(vals2, ddof=1) if len(vals2) > 1 else 0.0
                        se_diff = math.sqrt((std1**2) / len(vals1) + (std2**2) / len(vals2))
                        diff_mean = (mean2 - mean1) * 100
                        diff_se = se_diff * 100

                        sig_records.append({
                            'position': pos,
                            'diff_mean_pct': diff_mean,
                            'diff_se_pct': diff_se,
                            'pvalue': pvalue
                        })

                all_sig_map[category] = sig_records

        # Combine positions that are significant in any category
            combined_positions = sorted({rec['position'] for recs in all_sig_map.values() for rec in recs})
            if not combined_positions:
                print(f"No significant differences between {charge_state1} and {charge_state2} (alpha={alpha}) for any category")
                continue

        # Build arrays per category for combined positions
            pos_arr = np.array(combined_positions)
            cat_values = {}
            for cat in CATEGORIES:
                rec_map = {r['position']: r for r in all_sig_map.get(cat, [])}
                means = np.array([rec_map.get(p, {'diff_mean_pct': 0.0})['diff_mean_pct'] for p in combined_positions])
                ses = np.array([rec_map.get(p, {'diff_se_pct': 0.0})['diff_se_pct'] for p in combined_positions])
                pvals = np.array([rec_map.get(p, {'pvalue': np.nan})['pvalue'] for p in combined_positions])
                cat_values[cat] = {'means': means, 'ses': ses, 'pvals': pvals}

        # Plot stacked bars (handle positive and negative stacking separately)
            fig, ax = plt.subplots(figsize=(12, 6))
            pos_bottoms = np.zeros_like(pos_arr, dtype=float)
            neg_bottoms = np.zeros_like(pos_arr, dtype=float)
            for cat in CATEGORIES:
                vals = cat_values[cat]['means']
                errs = cat_values[cat]['ses']
                pos_heights = np.where(vals > 0, vals, 0.0)
                neg_heights = np.where(vals < 0, vals, 0.0)

                if np.any(pos_heights != 0):
                    ax.bar(pos_arr, pos_heights, bottom=pos_bottoms,
                           color=CATEGORY_COLORS[cat], edgecolor=CATEGORY_COLORS[cat], linewidth=0.5,
                           yerr=errs, capsize=2, error_kw=dict(ecolor='black', lw=0.8, capsize=2, capthick=0.8))
                    pos_bottoms = pos_bottoms + pos_heights

                if np.any(neg_heights != 0):
                    ax.bar(pos_arr, neg_heights, bottom=neg_bottoms,
                           color=CATEGORY_COLORS[cat], edgecolor=CATEGORY_COLORS[cat], linewidth=0.5,
                           yerr=errs, capsize=2, error_kw=dict(ecolor='black', lw=0.8, capsize=2, capthick=0.8))
                    neg_bottoms = neg_bottoms + neg_heights

            ax.axhline(0, color='black', linewidth=1)
            ax.set_xlabel('Backbone Position', fontsize=14)
            ax.set_ylabel('\u0394 UVPD fragment ion intensity (%)', fontsize=14)
            ax.set_title(f'{charge_state2} - {charge_state1}, (P \u2264 {alpha})', fontsize=16)

            # Symmetrical y-axis scaling around max absolute stacked value
            max_pos_val = pos_bottoms.max() if pos_bottoms.size else 0
            max_neg_val = neg_bottoms.min() if neg_bottoms.size else 0
            y_top = max_pos_val * 1.1 if max_pos_val != 0 else 0.1
            y_bottom = max_neg_val * 1.1 if max_neg_val != 0 else -0.1
            ax.set_ylim(y_bottom, y_top)

            # X ticks spaced by 40
            max_position = int(positions[-1]) + 2
            tick_positions = list(range(1, max_position, 40))
            ax.set_xlim(1, max_position)
            ax.set_xticks(tick_positions)
            ax.set_xticklabels([str(p) for p in tick_positions], rotation=0, fontsize=12)

            for axis in ['top', 'bottom', 'left', 'right']:
                ax.spines[axis].set_linewidth(2)

            plt.tight_layout()

            # Save plot and CSV
            output_dir = globals().get('directory', '.')
            comp_dir = os.path.join(output_dir, 'charge-comparison\\')
            os.makedirs(comp_dir, exist_ok=True)
            filename_img = os.path.join(comp_dir, f"{charge_state2}-{charge_state1}.jpg")
            plt.savefig(filename_img)
            plt.close(fig)

            # Build combined CSV: one row per position with columns per category
            csv_records = []
            for i, pos in enumerate(combined_positions):
                rec = {'position': pos}
                for cat in CATEGORIES:
                    rec[f'diff_mean_pct_{cat}'] = float(cat_values[cat]['means'][i])
                    rec[f'diff_se_pct_{cat}'] = float(cat_values[cat]['ses'][i])
                    pval = cat_values[cat]['pvals'][i]
                    rec[f'pvalue_{cat}'] = float(pval) if (not np.isnan(pval)) else ''
                csv_records.append(rec)

            df_csv = pd.DataFrame(csv_records).sort_index(axis = 1)
            filename_csv = os.path.join(comp_dir, f"{charge_state2}_{charge_state1}.csv")
            df_csv.to_csv(filename_csv, index=False)


# Example usage
directory = r"Z:\Current student data\hr8758\Crown\20250113"
positions = [i for i in range(2, 161)]
filtered_results = analyze_dataset(directory, positions)
plot_difference_results(filtered_results)
