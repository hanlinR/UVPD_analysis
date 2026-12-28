# -*- coding: utf-8 -*-
"""
Created on Thu Mar 13 13:06:31 2025

@author: kylej
"""

import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import re
import os
from pathlib import Path

def process(protein_length, tsv, tafi, pattern):
    # Read both Excel files
    global charge_state
    global condition
    df1 = pd.read_csv(tsv, sep = "\t")
    df2 = pd.read_excel(tafi)

    # Merge datasets on mass columns
    merged = pd.merge(
        df1[['Charge', 'Monoisotopic Mass', 'Abundance']],
        df2[['ion type', 'position', 'Raw Intensity']],
        left_on='Abundance',
        right_on='Raw Intensity',
        how='inner'
    )

    match = re.search(pattern, tafi.stem)
    if match:
        charge_state, condition, replicate_number = match.groups()
        if condition is None:
            condition = 'unknown'

    if charge_state is not None:        
        merged = merged[merged['Charge'] <= int(charge_state[:-1])]    

    # Split data into a and x, and add N/C-term column
    n_term_df = merged[merged['ion type'].isin(['a', 'a+1'])].copy()
    n_term_df['N/C-term'] = 'N-terminal'
    c_term_df = merged[merged['ion type'].isin(['x', 'x+1'])].copy()
    c_term_df['N/C-term'] = 'C-terminal'
    combined_df = pd.concat([n_term_df, c_term_df], ignore_index=True)

    output_dir = tafi.parent.parent / "CSA"
    os.makedirs(output_dir, exist_ok=True)
    combined_name = os.path.join(output_dir, f"{charge_state}_{condition}_CSA.csv")
    combined_df.to_csv(combined_name, index=False)

    return combined_df

# Function to create combined plots with consistent colors
def create_plot(combined_df, foler, figsize=(12,7), name=None):

    # Define a consistent color map for charge states
    charge_colors = {
        1: '#1f77b4',  # blue
        2: '#ff7f0e',  # orange
        3: '#2ca02c',  # green
        4: '#d62728',  # red
        5: '#9467bd',  # purple
        6: '#8c564b',  # brown
        7: '#e377c2',  # pink
        8: '#7f7f7f',  # gray
        9: '#bcbd22' ,  # yellow-green
        10: '#8907F5',
        11: '#00DBCB'
    }

    full_positions = pd.RangeIndex(start=1, stop=protein_length+1, name='position')
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=figsize, sharex=True)
    all_charges = sorted(combined_df['Charge'].unique())

    # Generate colors for all charges, using predefined colors or generating new ones
    colormap = plt.cm.tab20
    colors = []
    for charge in all_charges:
        if charge in charge_colors:
            colors.append(charge_colors[charge])
        else:
            # Generate a color for charges beyond 11
            colors.append(mcolors.to_hex(colormap((charge - 1) % 20 / 20)))

    grouped = combined_df.groupby(['position', 'Charge', 'N/C-term'])['Abundance'].sum().reset_index()
    grouped['percentage'] = grouped.groupby(['position', 'N/C-term'])['Abundance'].transform(
        lambda x: x / x.sum() * 100 if x.sum() != 0 else 0
    )

    # Separate N-terminal and C-terminal data
    n_grouped = grouped[grouped['N/C-term'] == 'N-terminal']
    c_grouped = grouped[grouped['N/C-term'] == 'C-terminal']

    n_pivot = n_grouped.pivot(index='position', columns='Charge', values='percentage')
    n_pivot = n_pivot.reindex(full_positions, fill_value=0)
    n_pivot.plot(kind='bar', stacked=True, width=0.85, color=colors, ax=ax1, legend=False)
    ax1.set_title(f'N-terminal ions', fontsize=12)
    ax1.set_ylabel('%', fontsize=20)
    ax1.set_xlabel('')
    ax1.tick_params(axis='y', labelsize=20)
    ax1.set_ylim(0, 100)
    ax1.set_yticks([0, 50, 100])
    for spine in ax1.spines.values():
        spine.set_linewidth(2)

    c_pivot = c_grouped.pivot(index='position', columns='Charge', values='percentage')
    c_pivot = c_pivot.reindex(full_positions, fill_value=0)
    c_pivot.plot(kind='bar', stacked=True, width=0.85, color=colors, ax=ax2, legend=False)
    ax2.set_title(f'C-terminal ions', fontsize=12)
    ax2.set_xlabel('Backbone position', fontsize=20)
    ax2.set_ylabel('%', fontsize=20)
    ax2.tick_params(axis='both', labelsize=20)
    ax2.set_ylim(0, 100)
    ax2.set_yticks([0, 50, 100])
    ax2.set_xlim(-1, protein_length)
    ax2.set_xticks(range(0, protein_length+1, 40))
    ax2.set_xticklabels(range(0, protein_length+1, 40), rotation=0, ha='center')
    for spine in ax2.spines.values():
        spine.set_linewidth(2)

    # Create a shared legend for both plots
    handles = [plt.Rectangle((0,0),1,1, color=colors[i]) for i, charge in enumerate(all_charges)]
    fig.legend(handles, [f'{charge}+' for charge in all_charges],
               title='Charge State', bbox_to_anchor=(1.02, 0.5), loc='center left', fontsize=16, title_fontsize=16)

    output_dir = Path(foler) / "CSA"
    plt.tight_layout()
    os.makedirs(output_dir, exist_ok=True)
    output_name = name if name is not None else f"{charge_state}_{condition}"
    filename = os.path.join(output_dir, f"{output_name}_CSA.jpg")
    plt.savefig(filename, bbox_inches='tight', dpi=300)
    plt.close(fig)
    
def find_isodec_tsvs(folder):
    # IsoDec output layout: <folder>/Isodec/<basename>_unidecfiles/results.tsv
    # Returns a list of (basename, tsv_path) tuples
    isodec_dir = next((p for p in Path(folder).iterdir()
                       if p.is_dir() and p.name.lower() == 'isodec'), None)
    if isodec_dir is None:
        print(f"Warning: no 'Isodec' folder found in {folder}")
        return []

    found = []
    for tsv_file in sorted(isodec_dir.glob("*_unidecfiles/results.tsv")):
        basename = tsv_file.parent.name[:-len("_unidecfiles")]
        found.append((basename, tsv_file))
    return found


def listfiles(folder):
    df = pd.DataFrame({"tsv":[],'MSTAFI':[]})

    for basename, tsv_file in find_isodec_tsvs(folder):
        tafi_filename = f"{basename}_MS-TAFI_results.xlsx"
        tafi_path = Path(folder, 'tafi-isodec', tafi_filename)

        if tafi_path.exists():
            df.loc[len(df)] = [tsv_file, tafi_path]
        else:
            print(f"Warning: MS-TAFI file not found for {basename}")

    return df


def listfiles_by_basename(folder):
    # Alternative: Group files by full base name (before replicate number)
    # Groups all replicates of the same experimental condition together

    # Dictionary to group files by base name
    base_groups = {}

    for file_basename, tsv_file in find_isodec_tsvs(folder):
        # Base name = sample name without a trailing replicate number (_1, _2, ...)
        # e.g. "..._200avg_1" -> "..._200avg"; names without a replicate stay as is
        base_name = re.sub(r'_\d+$', '', file_basename)

        if base_name:
            tafi_filename = f"{file_basename}_MS-TAFI_results.xlsx"
            tafi_path = Path(folder, 'tafi-isodec', tafi_filename)

            if tafi_path.exists():
                if base_name not in base_groups:
                    base_groups[base_name] = {"tsv": [], "tafi": []}

                base_groups[base_name]["tsv"].append(tsv_file)
                base_groups[base_name]["tafi"].append(tafi_path)
            else:
                print(f"Warning: MS-TAFI file not found for {file_basename}")

    # Convert grouped data to dataframe (build rows as dicts to avoid pandas
    # trying to coerce the list-valued cells into a rectangular array)
    rows = [
        {"base_name": base_name, "tsv_list": files["tsv"], "tafi_list": files["tafi"]}
        for base_name, files in base_groups.items()
    ]
    df = pd.DataFrame(rows, columns=["base_name", "tsv_list", "tafi_list"])

    return df


def process_by_basename(protein_length, tsv_list, tafi_list, base_name):
    # Alternative: Process multiple replicates grouped by base name
    # Extracts charge_state and condition from the base_name instead of using regex pattern
    # Returns combined dataframe and saves CSV
    global charge_state
    global condition

    all_merged = []

    # Process each replicate pair
    for tsv, tafi in zip(tsv_list, tafi_list):
        df1 = pd.read_csv(tsv, sep="\t")
        df2 = pd.read_excel(tafi)

        merged = pd.merge(
            df1[['Charge', 'Monoisotopic Mass', 'Abundance']],
            df2[['ion type', 'position', 'Raw Intensity']],
            left_on='Abundance',
            right_on='Raw Intensity',
            how='inner'
        )
        all_merged.append(merged)

    # Combine all replicates
    merged = pd.concat(all_merged, ignore_index=True)

    # Extract charge_state and condition from base_name
    # Expected format: "10uM_Myo_mNBA_9+_PTCR20ms_7+_UVPD3mJ1p" -> charge_state="9+", condition extraction
    charge_match = re.search(r'(\d+[+-])', base_name)
    if charge_match:
        charge_state = charge_match.group(1)
        merged = merged[merged['Charge'] <= int(charge_state[:-1])]
    else:
        charge_state = 'unknown'

    # Try to extract condition (e.g., CID, UVPD, vT, etc.)
    condition_match = re.search(r'([A-Za-z]+\d+|vT\d+)', base_name)
    condition = condition_match.group(1) if condition_match else 'unknown'

    # Split data into a and x, and add N/C-term column
    n_term_df = merged[merged['ion type'].isin(['a', 'a+1'])].copy()
    n_term_df['N/C-term'] = 'N-terminal'
    c_term_df = merged[merged['ion type'].isin(['x', 'x+1'])].copy()
    c_term_df['N/C-term'] = 'C-terminal'
    combined_df = pd.concat([n_term_df, c_term_df], ignore_index=True)

    # Save combined CSV, named by base_name to keep it distinct per file group
    output_dir = Path(tafi_list[0]).parent.parent / "CSA"
    os.makedirs(output_dir, exist_ok=True)
    combined_name = os.path.join(output_dir, f"{base_name}_CSA.csv")
    combined_df.to_csv(combined_name, index=False)

    return combined_df


def draw_all(folder, pattern, protein_length):
    # Option 1: Process files one-by-one using pattern matching
    file_df = listfiles(folder)
    for (tsv, tafi) in file_df.values:
        combined_df = process(protein_length, tsv, tafi, pattern)
        create_plot(combined_df, folder)
    print(f'Processed {len(file_df)} files')


def draw_all_by_basename(folder, protein_length):
    # Option 2: Group by full base name instead of using pattern matching
    # Groups all replicates of the same experimental condition together
    file_df = listfiles_by_basename(folder)

    for idx, row in file_df.iterrows():
        base_name = row['base_name']
        tsv_list = row['tsv_list']
        tafi_list = row['tafi_list']

        # Process all replicates of this condition together
        combined_df = process_by_basename(protein_length, tsv_list, tafi_list, base_name)
        create_plot(combined_df, folder, name=base_name)

    print(f'Processed {len(file_df)} file groups')

# Example usage - User-defined parameters
folder = r"Z:\Current student data\hr8758\native neg\20260925_Cytc_UVPD"
pattern = r'(\d+\+)_.*?(\d+CE)?_?.*_(\d+)'  # Pattern to extract (charge_state, condition, replicate_number)
protein_length = 104  # Replace with your actual protein length e.g. 104, 162, 209
#draw_all(folder, pattern, protein_length)
draw_all_by_basename(folder, protein_length)

    