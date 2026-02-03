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

def process(protein_length, file1_path, file2_path):
    # Read both Excel files
    global df1
    global df2
    global charge_state
    global crown_ether
    df1 = pd.read_csv(file1_path, sep = "\t")
    df2 = pd.read_excel(file2_path)
    
    # Merge datasets on mass columns
    global merged
    merged = pd.merge(
        df1[['Charge', 'Monoisotopic Mass', 'Abundance']],
        df2[['ion type', 'Position', 'Raw Intensity', 'Observed mass', 'TIC adjusted Intensity']],
        left_on='Abundance',
        right_on='Raw Intensity',
        how='inner'
    )

    # search for charge state, crown ether, and replicate number in file1_path
    match = re.search(r'(\d+)\+_([0-9]+CE)_.*(\d+)_', str(file1_path))
    if match:
        charge_state, crown_ether, replicate_number = match.groups()

    # Filter by max charge if specified
    if charge_state is not None:        
        merged = merged[merged['Charge'] <= int(charge_state)]    
    
    # Split data into a and x
    n_term_df = merged[merged['ion type'].isin(['a', 'a+1'])]#,'b','c'])]
    c_term_df = merged[merged['ion type'].isin(['x', 'x+1'])]
    
    n_term_name = os.path.join(output_dir, f"{charge_state}_{crown_ether}_N-term_CSA.xlsx")
    n_term_df.to_excel(n_term_name)
    c_term_name = os.path.join(output_dir, f"{charge_state}_{crown_ether}_C-term_CSA.xlsx")
    c_term_df.to_excel(c_term_name)
    
    return(n_term_df, c_term_df)

# Function to create plots with consistent colors
def create_plot(dataframe, term, figsize=(3,24)):

    # Define a consistent color map for charge states
    # Using distinct colors for up to 9 charge states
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

    CEs = {
        '0CE': '0-18C6',
        '1CE': '1-18C6',
        '2CE': '2-18C6',
        '3CE': '3-18C6'
    }

    # Create complete position range
    full_positions = pd.RangeIndex(start=1, stop=protein_length+1, name='Position')
        
    # Process data
    grouped = dataframe.groupby(['Position', 'Charge'])['Abundance'].sum().reset_index()
    grouped['percentage'] = grouped.groupby('Position')['Abundance'].transform(
        lambda x: x / x.sum() * 100 if x.sum() != 0 else 0
    )
        
    # Pivot and reindex
    global pivot_df
    pivot_df = grouped.pivot(index='Position', columns='Charge', values='percentage')
    pivot_df = pivot_df.reindex(full_positions, fill_value=0)
        
    # Create figure with specified size
    fig, ax = plt.subplots(figsize=figsize)
        
    # Get unique charges in the data
    charges = sorted(grouped['Charge'].unique())
        
    # Create a list of colors for the charges present in the data
    colors = [charge_colors[charge] for charge in charges]
        
    # Plot on the created axes with consistent colors
    pivot_df.plot(kind='bar', stacked=True, width=0.85, color=colors, ax=ax)
        
    plt.title(f'{charge_state}+  {CEs[crown_ether]}  {term}', fontsize=20)
    plt.xlabel('Backbone Position', fontsize=25)
    plt.ylabel('%', fontsize=25)
        
    # Create a custom legend that maps charge states to their consistent colors
    handles = [plt.Rectangle((0,0),1,1, color=charge_colors[charge]) for charge in charges]
    plt.legend(handles, [f'{charge}+' for charge in charges],
               title='Charge State', bbox_to_anchor=(1.15, 0.5), loc='right', ncol=1)
    
        #plt.axvline(x=76, color='black', linestyle='-', linewidth=2)
    plt.xticks([0,160,40])
    plt.xticks(fontsize=16)
    ax.set_xticklabels([lbl.get_text() for lbl in ax.get_xticklabels()], rotation=0, ha='center')
    plt.yticks(fontsize=25)
    plt.ylim(0, 100)
    plt.yticks([0,50,100])
    plt.tight_layout()
    os.makedirs(output_dir, exist_ok=True)
    filename = os.path.join(output_dir, f"{charge_state}_{crown_ether}_{term}_CSA.jpg")
    plt.savefig(filename)
    plt.close(fig)
    
# Example usage
def listfiles(folder):
    tsv = Path(folder).rglob("*.tsv")
    MSTAFI = Path(folder).rglob("*MS-TAFI_results.xlsx")
    df = pd.DataFrame({"tsv": tsv, "MSTAFI": MSTAFI}).sort_values(by = "tsv", ignore_index = True)
    df["MSTAFI"] = df["MSTAFI"].sort_values(ignore_index = True)
    output_dir = Path(folder) / "CSA"
    os.makedirs(output_dir, exist_ok=True)

    return df, output_dir

folder = r"Z:\Current student data\hr8758\Crown\20250113"
figsize = (12,3.5)
protein_length = 162  # Replace with your actual protein length
# 104, 162

file_df, output_dir = listfiles(folder)
for (tsv, tafi) in file_df.values:
    (n_term_df, c_term_df) = process(protein_length, tsv, tafi)
    n_term_fig = create_plot(n_term_df, term = 'N-terminal ions', figsize=figsize)
    c_term_fig = create_plot(c_term_df, term = 'C-terminal ions', figsize=figsize)
    