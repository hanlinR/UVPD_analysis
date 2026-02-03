# -*- coding: utf-8 -*-
"""
Created on Thu Mar 13 13:06:31 2025

@author: kylej
"""

import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

def process_and_plot(protein_length, file1_path, file2_path, max_charge=None):
    # Read both Excel files
    global df1
    global df2
    df1 = pd.read_excel(file1_path)
    df2 = pd.read_excel(file2_path)
    
    # Merge datasets on mass columns
    global merged
    merged = pd.merge(
        df1[['Charge', 'Monoisotopic Mass', 'Abundance']],
        df2[['ion type', 'position', 'Raw Intensity', 'Observed mass', 'Normalized Intensity']],
        left_on='Abundance',
        right_on='Raw Intensity',
        how='inner'
    )
    
    # Filter by max charge if specified
    if max_charge is not None:
        merged = merged[merged['Charge'] <= max_charge]
    
    # Adjust positions for specific ion types
    c_term_ions = ['y', 'y-1', 'y-2', 'x', 'x+1', 'z']
    merged['adjusted_position'] = merged.apply(
        lambda row: protein_length - row['position'] if row['ion type'] in c_term_ions else row['position'],
        axis=1
    )
    
    
    # Split data into a and x
    n_term_df = merged[merged['ion type'].isin(['a'])]#, 'a+1'])]#,'b','c'])]
    c_term_df = merged[merged['ion type'].isin(['x', 'x+1'])]
    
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
        9: '#bcbd22'   # yellow-green
    }
    
    # Function to create plots with consistent colors
    def create_plot(dataframe, title, figsize=(3,24)):
        # Create complete position range
        full_positions = pd.RangeIndex(start=1, stop=protein_length+1, name='adjusted_position')
        
        # Process data
        grouped = dataframe.groupby(['adjusted_position', 'Charge'])['Abundance'].sum().reset_index()
        grouped['percentage'] = grouped.groupby('adjusted_position')['Abundance'].transform(
            lambda x: x / x.sum() * 100 if x.sum() != 0 else 0
        )
        
        # Pivot and reindex
        global pivot_df
        pivot_df = grouped.pivot(index='adjusted_position', columns='Charge', values='percentage')
        pivot_df = pivot_df.reindex(full_positions, fill_value=0)
        
        # Create figure with specified size
        fig, ax = plt.subplots(figsize=figsize)
        
        # Get unique charges in the data
        charges = sorted(grouped['Charge'].unique())
        
        # Create a list of colors for the charges present in the data
        colors = [charge_colors[charge] for charge in charges]
        
        # Plot on the created axes with consistent colors
        pivot_df.plot(kind='bar', stacked=True, width=0.85, color=colors, ax=ax)
        
        plt.title(title, fontsize=20)
        plt.xlabel('Backbone Position', fontsize=30)
        plt.ylabel('%', fontsize=30)
        
        # Create a custom legend that maps charge states to their consistent colors
        handles = [plt.Rectangle((0,0),1,1, color=charge_colors[charge]) for charge in charges]
        plt.legend(handles, [f'Charge {charge}' for charge in charges], 
                  title='Charge State', bbox_to_anchor=(1.05, 1), loc='best', ncol=len(charges)).remove()
        
        #plt.axvline(x=76, color='black', linestyle='-', linewidth=2)
        plt.xticks([])
        plt.yticks(fontsize=30)
        plt.ylim(0, 100)
        plt.yticks([0,50,100])
        plt.tight_layout()
        plt.show()
        
        return fig
    
    # Generate both plots
    figsize = (12,3.5)
    n_term_fig = create_plot(n_term_df, '', figsize=figsize)
    #c_term_fig = create_plot(c_term_df, 'C-terminal Ions Charge State Distribution', figsize=figsize)
    
    # Return the figures in case you want to save them programmatically
    return n_term_fig#, c_term_fig

# Example usage
protein_length = 104  # Replace with your actual protein length
# 104, 162
file1_path = r"Z:\Current student data\kjj865\Data\2024\Crown Ether\Publication Data\CytC\IsoDec\UniDec Results\02262025_CytC_CE_6+_3CE_UVPD_1p1o5mJ_1.xlsx"
file2_path = r"Z:\Current student data\kjj865\Data\2024\Crown Ether\Publication Data\CytC\IsoDec\MS-TAFI Results\02262025_CytC_CE_6+_3CE_UVPD_1p1o5mJ_1_MS-TAFI_results.xlsx"

process_and_plot(protein_length, file1_path, file2_path, max_charge=6)