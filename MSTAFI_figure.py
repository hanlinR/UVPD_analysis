# -*- coding: utf-8 -*-
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os
import re
from pathlib import Path

def read_MSTAFI(triplicate, p_len):
    MSTAFI_all = []
    
    for file in triplicate:
        MSTAFI = pd.read_excel(file)
            
        # Filter positions, removing first and last positions (usually false positives)
        MSTAFI = MSTAFI[MSTAFI['position'] > 2]
        MSTAFI = MSTAFI[MSTAFI['position'] < p_len - 2]
      
        MSTAFI_all.append(MSTAFI)
    
    return MSTAFI_all


def file_input(folder, groups):
    # Find all MS-TAFI result files. Files with _apo and _holo ending are ignored and needed to be combined using apo-holo_combine.py first.
    src = Path(folder, 'tafi')
    files = list(Path(src).rglob("*_MS-TAFI_results.xlsx"))
    valid_files = [f for f in files if not os.path.basename(f).startswith('~$')]
    filenames = [f.name for f in valid_files]

    if not valid_files:
        print(f"No MS-TAFI result files found in {folder}")
        return pd.DataFrame()

    file_df = pd.DataFrame({'filename': filenames, 'path': valid_files})
    file_df['charge'] = file_df['filename'].apply(
        lambda x: re.search(r'_(\d+[+-])_', x).group(1) if re.search(r'_(\d+[+-])_', x) else None
    )
    # Extract feature (e.g., "vT100")
    file_df['temp'] = file_df['filename'].apply(
        lambda x: re.search(r'_(vT\d+)_', x).group(1) if re.search(r'_(vT\d+)_', x) else None
    )
    file_df['buffer'] = file_df['filename'].apply(
        lambda x: re.search(r'Myo_([A-Za-z0-9]+)_', x).group(1) if re.search(r'Myo_([A-Za-z0-9]+)_', x) else None
    )
    file_df['apo_holo'] = file_df['filename'].apply(
        lambda x: 'apo' if 'apo' in x else 'holo'
    )
    file_df['CEs'] = file_df['filename'].apply(
        lambda x: re.search(r'\d+\+_(\d+CE)_', x).group(1) if re.search(r'\d+\+_(\d+CE)_', x) else None
    )
    file_list = file_df.groupby(groups)['path'].apply(list).reset_index()

    return file_list


def file_input_by_basename(folder):
    # Alternative: Group files by full base name (before the trailing _{replicate}_MS-TAFI_results.xlsx)
    # This groups all replicates of the same (potentially complex) filename together,
    # regardless of what terms are embedded in the filename.
    src = Path(folder, 'tafi')
    files = list(Path(src).rglob("*_MS-TAFI_results.xlsx"))
    valid_files = [f for f in files if not os.path.basename(f).startswith('~$')]

    if not valid_files:
        print(f"No MS-TAFI result files found in {folder}")
        return pd.DataFrame()

    # Extract base name (everything before _{digit}_MS-TAFI_results.xlsx)
    file_df = pd.DataFrame({'path': valid_files})
    file_df['filename'] = file_df['path'].apply(lambda x: os.path.basename(x))

    # Extract base name using regex: match everything before the trailing "_\d+_MS-TAFI_results.xlsx"
    # (the replicate number is the last "_<number>" segment before the file suffix)
    # The replicate number is optional: files without it (single runs) form their own group.
    file_df['base_name'] = file_df['filename'].apply(
        lambda x: re.sub(r'(_\d+)?_MS-TAFI_results\.xlsx$', '', x)
    )

    # Group by base name
    file_list = file_df.groupby('base_name', sort=False)['path'].apply(list).reset_index()
    file_list.rename(columns={'base_name': 'group'}, inplace=True)

    return file_list

def plot_figure(output_csv, p_len, output_folder):
    protein_colors = {
        "a": "#B4D496",
        "b": "#A0BEEE",
        "c": "#FF8A8A",
        "x": "#00B050",
        "y": "#3764AA",
        "z": "#C00000"
    }
    
    trip = pd.read_csv(output_csv)
    fig, ax = plt.subplots(figsize=(10, 3))
    
    # Calculate stacked bar heights and error bars per position
    positions_data = {}
    for pos in trip['position'].unique():
        pos_data = trip[trip['position'] == pos]
        positions_data[pos] = {
            'types': pos_data['type'].tolist(),
            'heights': (pos_data['mean_int'] * 100).tolist(),
            'errors': pos_data['sd'].tolist(),
            'total_height': (pos_data['mean_int'] * 100).sum(),
            'total_error': np.sqrt(np.sum((pos_data['sd'] * 100)**2))
        }
    
    bottom_vals = np.zeros(len(positions_data))
    positions = sorted(positions_data.keys())
    all_types = trip['type'].unique()
    
    for ion_type in all_types:
        heights = []
        for pos in positions:
            pos_info = positions_data[pos]
            if ion_type in pos_info['types']:
                idx = pos_info['types'].index(ion_type)
                heights.append(pos_info['heights'][idx])
            else:
                heights.append(0)
        
        ax.bar(positions, heights, bottom=bottom_vals,
               width=1, color=protein_colors.get(ion_type, '#808080'), 
               edgecolor='none', label=ion_type)
        
        bottom_vals += np.array(heights)
    
    # Add error bars (one per position at the top of stacked bars)
    error_positions = []
    error_heights = []
    error_values = []
    
    for pos in positions:
        pos_info = positions_data[pos]
        error_positions.append(pos)
        error_heights.append(pos_info['total_height'])
        error_values.append(pos_info['total_error'])
    
    ax.errorbar(error_positions, error_heights, yerr=error_values,
                fmt='none', ecolor='gray', elinewidth=0.8, capsize=2, capthick=0.8)

    # Set y-axis limits and ticks
    y_max = max(error_heights) * 1.1  # Add 10% margin for error bars
    ax.set_ylim(0, y_max)
    tick_step = y_max / 3  # Create approximately 3-4 ticks (0, tick_step, 2*tick_step, 3*tick_step)
    ax.set_yticks(np.arange(0, y_max + tick_step * 0.1, tick_step))

    ax.set_xlim(0, p_len)
    ax.set_xlabel('Backbone Position', fontsize=15, fontweight='bold')
    ax.set_ylabel('Relative Intensity', fontsize=15, fontweight='bold')
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda y, _: f'{y:.0f}%'))
    ax.set_xticks(range(0, p_len + 1, 20))
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.tick_params(axis='both', labelsize=15)
    plt.tight_layout()
    os.makedirs(output_folder, exist_ok=True)

    # Save figure to tafi_plot subfolder
    basename = os.path.basename(output_csv).replace('.csv', '.jpg')
    output_jpg = os.path.join(output_folder, basename)
    plt.savefig(output_jpg, dpi=600, bbox_inches='tight', facecolor='none')
    plt.close()

def results(triplicate, p_len, output_folder):
# Flatten list if nested
    if isinstance(triplicate, list) and len(triplicate) > 0:
        if isinstance(triplicate[0], list):
            triplicate = [item for sublist in triplicate for item in sublist]
    
    MSTAFI_list = read_MSTAFI(triplicate, p_len)
    trip = pd.concat(MSTAFI_list, ignore_index=True)
    grouped = trip.groupby(['ion type', 'position']).agg(
            count=('TIC adjusted Intensity', 'count'),
            mean_int=('TIC adjusted Intensity', 'mean'),
            sd=('TIC adjusted Intensity', 'std')
            ).reset_index()
    
    grouped['sd'] = grouped['sd'].fillna(0)
    
    # Only filter by count > 1 if there are multiple files (triplicates/duplicates)
    if len(triplicate) > 1:
        grouped = grouped[grouped['count'] > 1]
    
    def map_type(ion_type):
        if ion_type in ['a', 'a+1']:
            return 'a'
        elif ion_type in ['y', 'y-1', 'y-2']:
            return 'y'
        elif ion_type in ['x', 'x+1']:
            return 'x'
        else:
            return ion_type
    
    grouped['type'] = grouped['ion type'].apply(map_type)
    
    final = grouped.groupby(['type', 'position']).agg(
        mean_int=('mean_int', 'sum'),
        sd=('sd', lambda x: np.sqrt(np.sum(x**2)))
    ).reset_index()

    total_intensity = final['mean_int'].sum()
    final['mean_int'] = final['mean_int'] / total_intensity
    final['sd'] = final['sd'] / total_intensity

    # Remove fragments where sd > 50% of intensity
    final = final[final['sd'] <= final['mean_int'] * 0.5]

    seq_cov = len(final['position'].unique()) / p_len

    os.makedirs(output_folder, exist_ok=True)
    basename = os.path.basename(triplicate[0]).replace('.xlsx', '_trip.csv')
    output_csv = os.path.join(output_folder, basename)
    final.to_csv(output_csv, index=False)
    
    plot_figure(output_csv, p_len, output_folder)
    
    return seq_cov

def p_len_cal(protein, folder):
    protein_file = os.path.join(os.path.dirname(folder), f"{protein}.txt")
    with open(protein_file, 'r') as f:
        protein_seq = f.readline().strip()
        p_len = len(protein_seq)
    return p_len

def MSTAFI_seq(folder, protein, groups):
    # Group replicated files by extracted terms (charge, buffer, apo_holo, etc.)
    file_list = file_input(folder, groups)
    p_len = p_len_cal(protein, folder)

    if file_list.empty:
        return file_list, None, None

    output_folder = os.path.join(folder, 'tafi_plot')
    os.makedirs(output_folder, exist_ok=True)
    file_list['seq'] = file_list['path'].apply(lambda x: results(x, p_len, output_folder))
    print(file_list)

    return file_list, p_len, output_folder


def MSTAFI_seq_filename(folder, protein):
    # Alternative to MSTAFI_seq: group replicated files by filename instead of by terms.
    # Use this when filenames are too complex/inconsistent for term-based regex grouping.
    # Replicate number must be the trailing "_{number}" segment before "_MS-TAFI_results.xlsx".
    file_list = file_input_by_basename(folder)
    p_len = p_len_cal(protein, folder)

    if file_list.empty:
        print(f"No files to process in {folder}")
        return file_list, None, None

    output_folder = os.path.join(folder, 'tafi_plot')
    os.makedirs(output_folder, exist_ok=True)
    file_list['seq'] = file_list['path'].apply(lambda x: results(x, p_len, output_folder))
    print(file_list)

    return file_list, p_len, output_folder


folder = r"Z:\Current student data\hr8758\native neg\20260930_vT_Cytc"
protein = "Cytc"                                                         # use the text file with protein sequence to calculate protein length
groups = ['charge','buffer','apo_holo']                  # group data as replicates by these features ['charge', 'temp', 'buffer', 'apo_holo', 'CEs']
# sequence_results, p_len, output_folder = MSTAFI_seq(folder, protein)
sequence_results, p_len, output_folder = MSTAFI_seq_filename(folder, protein)
    
    
def redraw(folder, protein):
    p_len = p_len_cal(protein, folder)
    output_folder = os.path.join(folder, 'tafi_plot')

    trip_csvs = Path(output_folder).rglob("*_trip.csv")
    for csv_file in trip_csvs:
        plot_figure(csv_file, p_len, output_folder)
    print("\nProcessing complete!")

# redraw(folder, protein)
