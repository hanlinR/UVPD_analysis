# -*- coding: utf-8 -*-
"""
MSTAFI Figure Generator
Translated from R code to Python
Processes MS-TAFI results and generates figures
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os
import re
from pathlib import Path
from glob import glob


def read_MSTAFI(triplicate, p_len):
    """
    Read MSTAFI Excel files and filter positions
    
    Parameters:
    -----------
    triplicate : list
        List of file paths to MS-TAFI result files
    p_len : int
        Protein sequence length
    
    Returns:
    --------
    list of DataFrames
    """
    MSTAFI_all = []
    
    for file in triplicate:
        MSTAFI = pd.read_excel(file, sheet_name='MS-TAFI_results')
        
        # Filter positions
        MSTAFI = MSTAFI[MSTAFI['position'] > 1]
        MSTAFI = MSTAFI[MSTAFI['position'] < p_len - 1]
        
        MSTAFI_all.append(MSTAFI)
    
    return MSTAFI_all


def file_input(folder):
    """
    Search for MS-TAFI result files and extract metadata from filenames
    
    Parameters:
    -----------
    folder : str
        Path to folder containing MS-TAFI result files
    
    Returns:
    --------
    DataFrame with grouped filenames by charge, temp, and apo_holo
    """
    # Find all MS-TAFI result files
    pattern = os.path.join(folder, "*_MS-TAFI_results.xlsx")
    files = glob(pattern)
    
    # Filter out temporary Excel files
    valid_files = [f for f in files if not os.path.basename(f).startswith('~$')]
    
    if not valid_files:
        print(f"No MS-TAFI result files found in {folder}")
        return pd.DataFrame()
    
    # Create DataFrame
    file_df = pd.DataFrame({'filename': valid_files})
    
    # Extract category (everything after "10uM")
    file_df['category'] = file_df['filename'].apply(lambda x: re.sub(r'.*10uM', '', x))
    
    # Extract charge state (e.g., "5+", "6-")
    file_df['charge'] = file_df['category'].apply(
        lambda x: re.search(r'(\d+[+-])', x).group(1) if re.search(r'(\d+[+-])', x) else None
    )
    
    # Extract temperature (e.g., "vT100")
    file_df['temp'] = file_df['category'].apply(
        lambda x: re.search(r'(vT\d+)', x).group(1) if re.search(r'(vT\d+)', x) else None
    )
    
    # Determine apo/holo
    file_df['apo_holo'] = file_df['category'].apply(
        lambda x: 'apo' if '_apo_' in x else 'holo'
    )
    
    # Group by charge, temp, apo_holo and aggregate filenames into lists
    file_list = file_df.groupby(['charge', 'temp', 'apo_holo'])['filename'].apply(list).reset_index()
    
    return file_list




def plot_figure(output_csv, p_len, output_folder):
    """
    Create bar plot from CSV data with error bars
    
    Parameters:
    -----------
    output_csv : str
        Path to CSV file with processed data
    p_len : int
        Protein sequence length
    output_folder : str
        Path to output folder
    """
    protein_colors = {
        "a": "#B4D496",
        "b": "#A0BEEE",
        "c": "#FF8A8A",
        "x": "#00B050",
        "y": "#3764AA",
        "z": "#C00000"
    }
    
    # Read CSV
    trip = pd.read_csv(output_csv)
    
    # Create figure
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
            'total_error': (pos_data['sd'] * 100).sum()
        }
    
    # Plot stacked bars for each type
    bottom_vals = np.zeros(len(positions_data))
    positions = sorted(positions_data.keys())
    
    # Get all unique types in order for consistent stacking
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
    
    # Set axis properties
    ax.set_xlim(0, p_len)
    ax.set_xlabel('Backbone Position', fontsize=15, fontweight='bold')
    ax.set_ylabel('Relative Intensity', fontsize=15, fontweight='bold')
    
    # Set y-axis to percentage
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda y, _: f'{y:.0f}%'))
    
    # Set x-axis ticks
    ax.set_xticks(range(0, p_len + 1, 20))
    
    # Remove spines
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    
    # Adjust tick parameters
    ax.tick_params(axis='both', labelsize=15)
    
    # Tight layout
    plt.tight_layout()
    
    # Create output directory if it doesn't exist
    os.makedirs(output_folder, exist_ok=True)
    
    # Save figure to tafi_plot subfolder
    basename = os.path.basename(output_csv).replace('.csv', '.jpg')
    output_jpg = os.path.join(output_folder, basename)
    plt.savefig(output_jpg, dpi=600, bbox_inches='tight', facecolor='none')
    plt.close()
    
    print(f"Saved plot: {output_jpg}")


def results(triplicate, p_len, output_folder):
    """
    Process triplicate MS-TAFI results
    
    Parameters:
    -----------
    triplicate : list
        List of file paths
    p_len : int
        Protein sequence length
    output_folder : str
        Path to output folder
    
    Returns:
    --------
    float : sequence coverage
    """
    # Flatten list if nested
    if isinstance(triplicate, list) and len(triplicate) > 0:
        if isinstance(triplicate[0], list):
            triplicate = [item for sublist in triplicate for item in sublist]
    
    # Read all MSTAFI files
    MSTAFI_list = read_MSTAFI(triplicate, p_len)
    
    # Combine all dataframes
    trip = pd.concat(MSTAFI_list, ignore_index=True)
    
    # Group by ion type and position, calculate statistics
    grouped = trip.groupby(['ion type', 'position']).agg(
        count=('TIC adjusted Intensity', 'count'),
        mean_int=('TIC adjusted Intensity', 'mean'),
        sd=('TIC adjusted Intensity', 'std')
    ).reset_index()
    
    # Fill NaN with 0 for SD
    grouped['sd'] = grouped['sd'].fillna(0)
    
    # Filter: keep only positions with count > 1
    grouped = grouped[grouped['count'] > 1]
    
    # Map ion types to simplified categories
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
    
    # Group by type and position, sum mean_int and combine SD
    final = grouped.groupby(['type', 'position']).agg(
        mean_int=('mean_int', 'sum'),
        sd=('sd', lambda x: np.sqrt(np.sum(x**2)))
    ).reset_index()
    
    # Normalize by total intensity
    total_intensity = final['mean_int'].sum()
    final['mean_int'] = final['mean_int'] / total_intensity
    final['sd'] = final['sd'] / total_intensity
    
    # Calculate sequence coverage
    seq_cov = len(final['position'].unique()) / p_len
    
    # Create output directory if it doesn't exist
    os.makedirs(output_folder, exist_ok=True)
    
    # Save to CSV in tafi_plot subfolder
    basename = os.path.basename(triplicate[0]).replace('.xlsx', '_trip.csv')
    output_csv = os.path.join(output_folder, basename)
    final.to_csv(output_csv, index=False)
    print(f"Saved results: {output_csv}")
    
    # Plot
    plot_figure(output_csv, p_len, output_folder)
    
    return seq_cov




def MSTAFI_seq(folder, p_len):
    """
    Process all MS-TAFI results in folder
    
    Parameters:
    -----------
    folder : str
        Path to folder containing MS-TAFI result files
    p_len : int
        Protein sequence length
    
    Returns:
    --------
    DataFrame with sequence coverage for each group
    """
    file_list = file_input(folder)
    
    if file_list.empty:
        return file_list
    
    # Create output folder
    output_folder = os.path.join(folder, 'tafi_plot')
    os.makedirs(output_folder, exist_ok=True)
    
    # Apply results function to each group of filenames
    file_list['seq'] = file_list['filename'].apply(lambda x: results(x, p_len, output_folder))
    
    return file_list


folder = r"Z:\Current student data\hr8758\native neg\20260121"
protein = "Myo"
protein_file = os.path.join(os.path.dirname(folder), f"{protein}.txt")

with open(protein_file, 'r') as f:
    protein_seq = f.readline().strip()
    p_len = len(protein_seq)

# Create output folder
output_folder = os.path.join(folder, 'tafi_plot')
os.makedirs(output_folder, exist_ok=True)

# Create output folder
output_folder = os.path.join(folder, 'tafi_plot')
os.makedirs(output_folder, exist_ok=True)
    
print(f"Protein: {protein}")
print(f"Protein length: {p_len}")
print(f"Processing folder: {folder}")
print(f"Output folder: {output_folder}")
    
# Process all MS-TAFI results
sequence_results = MSTAFI_seq(folder, p_len)
    
print("\nSequence coverage results:")
print(sequence_results)
    
# Additional plotting of all trip.csv files in tafi_plot subfolder
trip_csvs = glob(os.path.join(output_folder, "*trip.csv"))
for csv_file in trip_csvs:
    plot_figure(csv_file, p_len, output_folder)
    
print("\nProcessing complete!")
