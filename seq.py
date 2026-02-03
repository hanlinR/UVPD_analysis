from pathlib import Path
import pandas as pd
import csv
import sys
import re
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

def seq(folder, pro_len):
    # collect seq_cov values per (charge_state, crown_ether)
    seq_values = {}
    src = Path(folder)
    tafi = list(src.rglob('*MS-TAFI_results.xlsx'))
    for f in tafi:
        match = re.search(r'(\d+\+)_([0-9]+CE)_.*(\d+)_', str(f))
        if not match:
            continue
        charge_state, crown_ether, replicate_number = match.groups()

        df = pd.read_excel(str(f), header=0)
        if 'ppm error' not in df.columns or 'Position' not in df.columns:
            continue

        median_ppm = df['ppm error'].median()
        position_data = df[abs(df['ppm error'] - median_ppm) <= 5]

        cleavage = position_data['Position'].nunique()
        seq_cov = cleavage / (pro_len - 1) if (pro_len - 1) > 0 else 0.0

        key = (charge_state, crown_ether)
        seq_values.setdefault(key, []).append(seq_cov)

    # compute mean and standard deviation per key, write to Excel
    results = {}
    rows = []
    for (charge_state, crown_ether), vals in seq_values.items():
        # discard a single low outlier replicate if it's <= 80% of the mean of the other replicates
        kept_vals = list(vals)
        if len(vals) >= 3:
            marks = []
            for i, v in enumerate(vals):
                others = [x for j, x in enumerate(vals) if j != i]
                mean_others = sum(others) / len(others)
                if v <= 0.8 * mean_others:
                    marks.append(i)
            # only discard if exactly one replicate is flagged
            if len(marks) == 1:
                del kept_vals[marks[0]]

        s = pd.Series(kept_vals)
        mean_cov = float(s.mean()) if len(kept_vals) > 0 else 0.0
        std_cov = float(s.std(ddof=1)) if len(kept_vals) > 1 else 0.0
        results[(charge_state, crown_ether)] = (mean_cov, std_cov)
        rows.append({
            'charge_state': charge_state,
            'crown_ether': crown_ether,
            'mean_seq_cov': mean_cov,
            'seq_cov_std': std_cov,
            'n_replicates': len(vals),
            'n_used': len(kept_vals)
        })

    df_out = pd.DataFrame(rows, columns=['charge_state', 'crown_ether', 'mean_seq_cov', 'seq_cov_std', 'n_replicates', 'n_used'])
    out_path = Path(folder) / 'seq_summary.xlsx'
    df_out.to_excel(out_path, index=False)

    # -- Plotting: group by charge state (sorted descending) and crown ether (sorted ascending) --
    if not df_out.empty:
        # extract numeric ordering
        df_out['charge_int'] = df_out['charge_state'].str.extract(r'(\d+)').astype(int)
        df_out['crown_int'] = df_out['crown_ether'].str.extract(r'(\d+)').astype(int)

        # determine orderings: charge descending, crown ascending
        charge_order = df_out.groupby('charge_state')['charge_int'].first().sort_values(ascending=False).index.tolist()
        crown_order = df_out.groupby('crown_ether')['crown_int'].first().sort_values().index.tolist()

        # pivot mean and std to have charge_state as index and crown_ether as columns
        mean_pivot = df_out.pivot(index='charge_state', columns='crown_ether', values='mean_seq_cov').reindex(index=charge_order, columns=crown_order)
        std_pivot = df_out.pivot(index='charge_state', columns='crown_ether', values='seq_cov_std').reindex(index=charge_order, columns=crown_order)

        # plot grouped bar chart with error bars
        ax = mean_pivot.plot(kind='bar', yerr=std_pivot, figsize=(10, 6), capsize=4)
        ax.set_xlabel('Charge state')
        ax.set_ylabel('Sequence coverage (%)')
        ax.legend(title='Crown ether', bbox_to_anchor=(1.02, 1), loc='upper left')

        # Ensure x-axis labels are horizontal
        ax.tick_params(axis='x', rotation=0)
        ax.set_xticklabels([lbl.get_text() for lbl in ax.get_xticklabels()], rotation=0, ha='center')

        # Format y-axis as percentage
        ax.yaxis.set_major_formatter(PercentFormatter(1.0))

        plt.tight_layout()

        out_fig = Path(folder) / 'seq_cov_bar.png'
        plt.savefig(out_fig, dpi=300)
        plt.close()

    return results


folder = r"Z:\Current student data\hr8758\Crown\20250103"
pro_len = 209
seq(folder, pro_len)



