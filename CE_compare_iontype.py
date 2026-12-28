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


def analyze_dataset(directory, positions, protein, pattern, fileend = '.*MS-TAFI_results.xlsx$'):
    raw_data = {}
    filtered_results = {}
    total_filtered_results = {}
    
    # First pass: Collect all ion data into nested structure:
    # raw_data[(charge_state, condition)][position][category][replicate] = summed intensity
    for filename in os.listdir(os.path.join(directory, 'tafi\\')):
        if filename.startswith("~$"):
            continue
        re_pro = re.escape(protein)
        if re.search(f'{re_pro}_'+fileend, filename):
            file_path = os.path.join(directory,'tafi\\', filename)
            df = pd.read_excel(file_path)

            # Extract identifying features from the filename
            match = re.search(pattern, filename)
            if match:
                charge_state, condition, replicate_number = match.groups()
                key = (charge_state, condition or '00')

                if key not in raw_data:
                    raw_data[key] = {}

                # For each position and ion type, accumulate the intensity into the category sum
                for position in positions:
                    if position not in raw_data[key]:
                        raw_data[key][position] = {}

                    position_data = df[df['position'] == position]

                    for ion_type in ['a', 'a+1', 'b', 'c', 'x', 'x+1', 'y', 'y-1', 'y-2', 'z']:
                        category = ION_CATEGORY_MAP.get(ion_type)
                        if category is None:
                            continue

                        matching = position_data[position_data["ion type"] == ion_type]
                        if matching.empty:
                            continue

                        intensity = matching["TIC adjusted Intensity"].iloc[0]
                        if category not in raw_data[key][position]:
                            raw_data[key][position][category] = {'1': 0.0, '2': 0.0, '3': 0.0}
                        raw_data[key][position][category][replicate_number] += float(intensity)

    # Second pass: For each (charge_state, condition) produce filtered results per position and per category.
    for key in raw_data:
        filtered_results[key] = []

        for pos in positions:
            for category in CATEGORIES:
                if pos in raw_data[key] and category in raw_data[key][pos]:
                    replicate_sums = raw_data[key][pos][category]
                else:
                    replicate_sums = {'1': 0.0, '2': 0.0, '3': 0.0}

                # Apply the >=2 non-zero replicate filter per category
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


def plot_results(results, protein, output_dir=None):

    if output_dir is None:
        output_dir = globals().get('directory', '.')

    # Group results by charge state
    charge_groups = {}
    for key in results:
        charge_state, condition = key
        if charge_state not in charge_groups:
            charge_groups[charge_state] = []
        charge_groups[charge_state].append((condition, results[key]))

    # For each charge state and each condition, create a separate figure and save
    for charge_state, ces_data in charge_groups.items():
        ces_data.sort() 
        for condition, data in ces_data:
            # Prepare data for plotting: build lookup by (position, category)
            lookup = {}
            positions = sorted({d['position'] for d in data})
            for rec in data:
                lookup[(rec['position'], rec['ion_type'])] = rec

            # Build arrays per category aligned to positions
            positions_arr = np.array(positions)

            category_series = {}
            for cat in CATEGORIES:
                mean = []
                stds = []
                for pos in positions:
                    rec = lookup.get((pos, cat), {'mean_intensity': 0.0, 'std_intensity': 0.0})
                    mean.append(rec['mean_intensity'] * 100)
                    stds.append(rec['std_intensity'] * 100)
                category_series[cat] = {'mean': np.array(mean), 'stds': np.array(stds)}

            # Determine y axis max from stacked sums of positive parts
            pos_sums = np.zeros_like(positions_arr, dtype=float)
            neg_sums = np.zeros_like(positions_arr, dtype=float)
            for cat in CATEGORIES:
                vals = category_series[cat]['mean']
                pos_sums += np.where(vals > 0, vals, 0)
                neg_sums += np.where(vals < 0, vals, 0)
            max_pos = pos_sums.max() if pos_sums.size else 0
            max_neg = neg_sums.min() if neg_sums.size else 0
            y_top = max_pos * 1.1 if max_pos != 0 else 1
            y_bottom = max_neg * 1.1 if max_neg != 0 else 0

            # Create figure
            fig, ax = plt.subplots(figsize=(8, 3))

            # Stack bars: handle positive and negative stacking separately
            pos_bottoms = np.zeros_like(positions_arr, dtype=float)
            neg_bottoms = np.zeros_like(positions_arr, dtype=float)
            for cat in CATEGORIES:
                vals = category_series[cat]['mean']
                errs = category_series[cat]['stds']

                pos_heights = np.where(vals > 0, vals, 0.0)
                neg_heights = np.where(vals < 0, vals, 0.0)

                # positive segments
                if np.any(pos_heights != 0):
                    ax.bar(positions_arr, pos_heights, bottom=pos_bottoms,
                           color=CATEGORY_COLORS[cat], edgecolor=CATEGORY_COLORS[cat], linewidth=0.5,
                           yerr=errs, capsize=2, error_kw=dict(ecolor='gray', lw=0.8, capsize=2, capthick=0.8))
                    pos_bottoms = pos_bottoms + pos_heights

                # negative segments
                if np.any(neg_heights != 0):
                    ax.bar(positions_arr, neg_heights, bottom=neg_bottoms,
                           color=CATEGORY_COLORS[cat], edgecolor=CATEGORY_COLORS[cat], linewidth=0.5,
                           yerr=errs, capsize=2, error_kw=dict(ecolor='gray', lw=0.8, capsize=2, capthick=0.8))
                    neg_bottoms = neg_bottoms + neg_heights

            ax.set_xlabel('Backbone position', fontsize=12)
            ax.set_ylabel('Relative Intensity (%)', fontsize=12)
            ax.set_title(f'{charge_state}, {condition}', fontsize=14)

            max_position = int(positions[-1]) + 2
            ax.set_xlim(1, max_position)
            # Show x-axis ticks spaced by 40 positions for readability
            tick_positions = list(range(1, max_position, 40))
            ax.set_xticks(tick_positions)
            ax.set_xticklabels([str(p) for p in tick_positions], rotation=0, fontsize=10)

            # Set y-limits to include both positive and negative stacked sums
            y_max = pos_bottoms.max() if pos_bottoms.size else 0
            # Add small buffer
            y_buffer_high = (abs(y_max) * 0.1) if y_max != 0 else 1
            ax.set_ylim(0, y_max + y_buffer_high)
            ax.tick_params(axis='y', labelsize=12)

            for axis in ['top', 'bottom', 'left', 'right']:
                ax.spines[axis].set_linewidth(2)

            plt.tight_layout()

            # Build filename and save into output_dir
            iontype_dir = os.path.join(output_dir, 'iontype\\')
            os.makedirs(iontype_dir, exist_ok=True)
            plt.savefig(os.path.join(iontype_dir, f"{protein}_{charge_state}_{condition}.jpg"))
            plt.close(fig)

            # Also save CSV containing plotted values (position, ion_type, mean, std)
            csv_records = []
            for i, pos in enumerate(positions):
                rec_row = {'position': pos}
                for cat in CATEGORIES:
                    rec = lookup.get((pos, cat), {'mean_intensity': 0.0, 'std_intensity': 0.0})
                    rec_row[f'mean_{cat}'] = rec['mean_intensity'] * 100
                    rec_row[f'std_{cat}'] = rec['std_intensity'] * 100
                csv_records.append(rec_row)
            df_csv = pd.DataFrame(csv_records)
            filename_csv = os.path.join(iontype_dir, f"{protein}_{charge_state}_{condition}.csv")
            df_csv.to_csv(filename_csv, index=False)
    print('complete individual conditions')



def plot_difference_results(results, raw_data, condition1, condition2, protein, positions, alpha=0.05):
    if not raw_data:
        raise RuntimeError("raw_data is empty. Run analyze_dataset(...) before calling plot_difference_results.")

    charge_groups = {}
    for key in results:
        charge_state, condition = key
        if charge_state not in charge_groups:
            charge_groups[charge_state] = {}
        charge_groups[charge_state][condition] = results[key]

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

    # Process each charge state group and create combined stacked difference plot/CSV
    for charge_state, ces_dict in charge_groups.items():
        if condition1 not in ces_dict or condition2 not in ces_dict:
            print(f"Skipping charge state {charge_state} as it doesn't have both {condition1} and {condition2}")
            continue

        key1 = (charge_state, condition1)
        key2 = (charge_state, condition2)

        # collect all records across categories (not just significant ones)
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
                sd_diff = math.sqrt((std1**2) / len(vals1) + (std2**2) / len(vals2))
                diff_mean = (mean2 - mean1) * 100
                diff_sd = sd_diff * 100
                if diff_sd > abs(diff_mean)*0.5:
                    diff_mean = 0
                    diff_sd = 0

                try:
                    tstat, pvalue = stats.ttest_ind(vals2, vals1, equal_var=False, nan_policy='omit')
                except Exception:
                    pvalue = np.nan

                all_records.append({
                    'position': pos,
                    'diff_mean': diff_mean,
                    'diff_sd': diff_sd,
                    'pvalue': pvalue,
                    'is_significant': pvalue < alpha if not np.isnan(pvalue) else False
                })

            all_records_map[category] = all_records

        # Combine all positions (not just significant ones)
        combined_positions = sorted({rec['position'] for recs in all_records_map.values() for rec in recs})
        if not combined_positions:
            print(f"No data for {charge_state} between {condition1} and {condition2}")
            continue

        pos_arr = np.array(combined_positions)
        cat_values = {}
        for cat in CATEGORIES:
            rec_map = {r['position']: r for r in all_records_map.get(cat, [])}
            mean = np.array([rec_map.get(p, {'diff_mean': 0.0})['diff_mean'] for p in combined_positions])
            sd = np.array([rec_map.get(p, {'diff_sd': 0.0})['diff_sd'] for p in combined_positions])
            pvals = np.array([rec_map.get(p, {'pvalue': np.nan})['pvalue'] for p in combined_positions])
            is_sig = np.array([rec_map.get(p, {'is_significant': False})['is_significant'] for p in combined_positions])
            cat_values[cat] = {'mean': mean, 'sd': sd, 'P': pvals, 'is_significant': is_sig}

        # Plot stacked bars with conditional coloring based on significance
        fig, ax = plt.subplots(figsize=(12, 6))
        pos_bottoms = np.zeros_like(pos_arr, dtype=float)
        neg_bottoms = np.zeros_like(pos_arr, dtype=float)
        
        for cat in CATEGORIES:
            vals = cat_values[cat]['mean']
            errs = cat_values[cat]['sd']
            is_sig = cat_values[cat]['is_significant']
            
            # Split into significant and non-significant for coloring
            for i, pos in enumerate(pos_arr):
                val = vals[i]
                err = errs[i]
                significant = is_sig[i]
                
                # Determine color: category color if significant, gray if not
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
        ax.set_xlabel('Backbone position', fontsize=14)
        ax.set_ylabel('\u0394 UVPD fragment ion intensity (%)', fontsize=14)
        ax.set_title(f'{charge_state}, {condition2}-{condition1}, (P \u2264 {alpha})', fontsize=16)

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
        comp_dir = os.path.join(output_dir, 'iontype\\')
        os.makedirs(comp_dir, exist_ok=True)
        filename_img = os.path.join(comp_dir, f"{protein}_{charge_state}, {condition2}-{condition1}.jpg")
        plt.savefig(filename_img)
        plt.close(fig)

        # Build combined CSV: one row per position with columns per category
        csv_records = []
        for i, pos in enumerate(combined_positions):
            rec = {'position': pos}
            for cat in CATEGORIES:
                rec[f'diff_mean_{cat}'] = float(cat_values[cat]['mean'][i])
                rec[f'diff_sd_{cat}'] = float(cat_values[cat]['sd'][i])
                pval = cat_values[cat]['P'][i]
                rec[f'pvalue_{cat}'] = float(pval) if (not np.isnan(pval)) else ''
                rec[f'is_significant_{cat}'] = cat_values[cat]['is_significant'][i]
            csv_records.append(rec)

        df_pos = pd.DataFrame({'position': positions})
        df_csv = pd.merge(df_pos, pd.DataFrame(csv_records).sort_index(axis = 1), on = 'position', how = 'outer')
        filename_csv = os.path.join(comp_dir, f"{protein}_{charge_state}_{condition2}-{condition1}.csv")
        df_csv.to_csv(filename_csv, index=False)
        print(f'processed {charge_state}, {condition2}-{condition1}')


# Example usage
directory = r"Z:\Current student data\hr8758\Crown\20260827_repeat"
protein = r'Cytc'                                        # search for protein name in the filename
pattern = r'(\d+\+)_.*?(\d+CE)?_?.*_(\d+)_'          # set a pattern to extract charge_state, UVPD condition and replicate_number in the filename. None match of condition report '00'.
#r'(\d+\+)_.*?(\d+CE)?_?.*_(\d+)_' for crown ether concentrations
positions = [i for i in range(2,103)]                    # range as protein length
filtered_results, raw_data = analyze_dataset(directory, positions, protein, pattern)  # can change fileend if needed by adding fileend='...'
plot_results(filtered_results, protein)
plot_difference_results(filtered_results, raw_data, '0CE', '1CE', protein, positions) # output is condition2 - condition1, default alpha=0.05
plot_difference_results(filtered_results, raw_data, '0CE', '2CE', protein, positions) # output is condition2 - condition1, default alpha=0.05
