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


def analyze_dataset(directory, positions, protein=None):
    raw_data = {}
    filtered_results = {}

    # raw_data[(charge_state, crown_ether)][position][category][replicate] = summed intensity
    for filename in os.listdir(os.path.join(directory, 'tafi')):
        if filename.startswith("~$"):
            continue

        if protein and protein.lower() not in filename.lower():
            continue

        if filename.endswith('MS-TAFI_results.xlsx'):
            file_path = os.path.join(directory, 'tafi', filename)

            df = pd.read_excel(file_path)
            grouped = df.groupby(['position', 'ion type'])['TIC adjusted Intensity'].first()

            # Extract identifying features from the filename
            match = re.search(r'(\d+\+)_([0-9]+CE)_.*(\d+)_', filename)
            if match:
                charge_state, crown_ether, replicate_number = match.groups()
                key = (charge_state, crown_ether)

                if key not in raw_data:
                    raw_data[key] = {}

                for (position, ion_type), intensity in grouped.items():
                    category = ION_CATEGORY_MAP.get(ion_type)
                    if position not in raw_data[key]:
                        raw_data[key][position] = {}
                    if category not in raw_data[key][position]:
                        raw_data[key][position][category] = {'1': 0.0, '2': 0.0, '3': 0.0}
                    raw_data[key][position][category][replicate_number] += float(intensity)
            else:
                print(f"Skipping file (pattern not matched): {filename}")

    # Second pass: For each (charge_state, CE) produce filtered results per position and per category.
    for key in raw_data:
        filtered_results[key] = []

        for pos in positions:
            for category in CATEGORIES:
                if pos in raw_data[key] and category in raw_data[key][pos]:
                    replicate_sums = raw_data[key][pos][category]
                else:
                    replicate_sums = {'1': 0.0, '2': 0.0, '3': 0.0}

                non_zero_replicates = sum(1 for v in replicate_sums.values() if v > 0)
                if non_zero_replicates >= 2:
                    intensities = [v for v in replicate_sums.values() if v > 0]
                    if intensities:
                        mean_intensity = np.mean(intensities)
                        std_intensity = np.std(intensities)
                    else:
                        mean_intensity = 0.0
                        std_intensity = 0.0
                else:
                    mean_intensity = 0.0
                    std_intensity = 0.0

                filtered_results[key].append({
                    'position': pos,
                    'ion_type': category,
                    'mean_intensity': mean_intensity,
                    'std_intensity': std_intensity
                })

    return filtered_results, raw_data


def plot_difference_results(results, raw_data, positions, protein, alpha=0.05):
    if not raw_data:
        raise RuntimeError("raw_data is empty. Run analyze_dataset(...) before calling plot_difference_results.")

    # Group results by charge state for 0CE only
    charge_groups = {}
    for key in results:
        charge_state, crown_ether = key
        if crown_ether == '0CE':
            charge_groups[charge_state] = results[key]

# Helper: rebuild per-position replicate sums for a specific category (applies the >=2 replicate filter)
    def build_position_replicates_for_category(key, category):
        if key not in raw_data:
            return {}

        position_sums = {}
        for pos, cat_dict in raw_data[key].items():
            if pos not in positions:
                continue
            if category not in cat_dict:
                continue
            rep_dict = cat_dict[category]
            non_zero_replicates = sum(1 for v in rep_dict.values() if v > 0)
            if non_zero_replicates >= 2:
                position_sums[pos] = {'1': float(rep_dict.get('1', 0.0)),
                                       '2': float(rep_dict.get('2', 0.0)),
                                       '3': float(rep_dict.get('3', 0.0))}
        return position_sums

    charge_state_list = sorted(charge_groups.keys())
    for charge_state1 in charge_state_list:
        for charge_state2 in charge_state_list:
            if abs(int(charge_state1[:-1]) - int(charge_state2[:-1])) != 1:
                continue
            
            key1 = (charge_state1, '0CE')
            key2 = (charge_state2, '0CE')
            
            all_records_map = {}
            for category in CATEGORIES:
                pos_reps_1 = build_position_replicates_for_category(key1, category)
                pos_reps_2 = build_position_replicates_for_category(key2, category)

                all_records = []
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

                    mean1 = np.mean(vals1)
                    mean2 = np.mean(vals2)
                    std1 = np.std(vals1, ddof=1) if len(vals1) > 1 else 0.0
                    std2 = np.std(vals2, ddof=1) if len(vals2) > 1 else 0.0
                    se_diff = math.sqrt((std1**2) / len(vals1) + (std2**2) / len(vals2))
                    diff_mean = (mean2 - mean1) * 100
                    diff_se = se_diff * 100
                    if diff_se > abs(diff_mean)*0.5:
                        diff_mean = 0
                        diff_se = 0

                    try:
                        tstat, pvalue = stats.ttest_ind(vals2, vals1, equal_var=False, nan_policy='omit')
                    except Exception:
                        pvalue = np.nan

                    all_records.append({
                        'position': pos,
                        'diff_mean_pct': diff_mean,
                        'diff_se_pct': diff_se,
                        'pvalue': pvalue,
                        'is_significant': pvalue < alpha if not np.isnan(pvalue) else False
                    })

                all_records_map[category] = all_records

            combined_positions = sorted({rec['position'] for recs in all_records_map.values() for rec in recs})
            if not combined_positions:
                print(f"No data for comparison between {charge_state1} and {charge_state2}")
                continue

            pos_arr = np.array(combined_positions)
            cat_values = {}
            for cat in CATEGORIES:
                rec_map = {r['position']: r for r in all_records_map.get(cat, [])}
                means = np.array([rec_map.get(p, {'diff_mean_pct': 0.0})['diff_mean_pct'] for p in combined_positions])
                ses = np.array([rec_map.get(p, {'diff_se_pct': 0.0})['diff_se_pct'] for p in combined_positions])
                pvals = np.array([rec_map.get(p, {'pvalue': np.nan})['pvalue'] for p in combined_positions])
                is_sig = np.array([rec_map.get(p, {'is_significant': False})['is_significant'] for p in combined_positions])
                cat_values[cat] = {'means': means, 'ses': ses, 'pvals': pvals, 'is_significant': is_sig}

            # Plot stacked bars with conditional coloring based on significance
            fig, ax = plt.subplots(figsize=(12, 6))
            pos_bottoms = np.zeros_like(pos_arr, dtype=float)
            neg_bottoms = np.zeros_like(pos_arr, dtype=float)
            
            for cat in CATEGORIES:
                vals = cat_values[cat]['means']
                errs = cat_values[cat]['ses']
                is_sig = cat_values[cat]['is_significant']
                
                for i, pos in enumerate(pos_arr):
                    val = vals[i]
                    err = errs[i]
                    significant = is_sig[i]
                    
                    bar_color = CATEGORY_COLORS[cat] if significant else '#D0D0D0'
                    
                    if val > 0:
                        ax.bar(pos, val, bottom=pos_bottoms[i],
                               color=bar_color, edgecolor=bar_color, linewidth=0.5,
                               yerr=err, capsize=2, error_kw=dict(ecolor='black', lw=0.8, capsize=2, capthick=0.8))
                        pos_bottoms[i] += val
                    elif val < 0:
                        ax.bar(pos, val, bottom=neg_bottoms[i],
                               color=bar_color, edgecolor=bar_color, linewidth=0.5,
                               yerr=err, capsize=2, error_kw=dict(ecolor='black', lw=0.8, capsize=2, capthick=0.8))
                        neg_bottoms[i] += val

            ax.axhline(0, color='black', linewidth=1)
            ax.set_xlabel('Backbone Position', fontsize=14)
            ax.set_ylabel('\u0394 UVPD fragment ion intensity (%)', fontsize=14)
            ax.set_title(f'{charge_state2} - {charge_state1}, (P \u2264 {alpha})', fontsize=16)

            max_pos_val = pos_bottoms.max() if pos_bottoms.size else 0
            max_neg_val = neg_bottoms.min() if neg_bottoms.size else 0
            y_top = max_pos_val * 1.1 if max_pos_val != 0 else 0.1
            y_bottom = max_neg_val * 1.1 if max_neg_val != 0 else -0.1
            ax.set_ylim(y_bottom, y_top)

            max_position = int(positions[-1]) + 2
            tick_positions = list(range(1, max_position, 40))
            ax.set_xlim(1, max_position)
            ax.set_xticks(tick_positions)
            ax.set_xticklabels([str(p) for p in tick_positions], rotation=0, fontsize=12)

            for axis in ['top', 'bottom', 'left', 'right']:
                ax.spines[axis].set_linewidth(2)

            plt.tight_layout()

            output_dir = globals().get('directory', '.')
            comp_dir = os.path.join(output_dir, 'charge-comparison\\')
            os.makedirs(comp_dir, exist_ok=True)
            filename_img = os.path.join(comp_dir, f"{protein}_{charge_state2}-{charge_state1}.jpg")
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
                    rec[f'is_significant_{cat}'] = cat_values[cat]['is_significant'][i]
                csv_records.append(rec)

            df_csv = pd.DataFrame(csv_records).sort_index(axis = 1)
            filename_csv = os.path.join(comp_dir, f"{protein}_{charge_state2}_{charge_state1}.csv")
            df_csv.to_csv(filename_csv, index=False)
            print(f"Processed {charge_state2} - {charge_state1}")


# Example usage
protein = "Ubq"
directory = r"Z:\Current student data\hr8758\Crown\20260909"
positions = [i for i in range(2,75)]
filtered_results, raw_data = analyze_dataset(directory, positions, protein)
plot_difference_results(filtered_results, raw_data, positions, protein)
