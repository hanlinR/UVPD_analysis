from os import path
from pathlib import Path
import pandas as pd
import re

def ccs_cal(K0file, charge_state, folder):
    Cal = pd.read_csv(Path(folder, 'CCS_cal.txt'), sep = ' ')
    row = Cal.loc[Cal.iloc[:, 0] == charge_state].iloc[0]
    x1, x2 = float(Cal.columns[1]), float(Cal.columns[2])
    y1, y2 = row.iloc[1], row.iloc[2]
    a = (y2 - y1) / (x2 - x1)
    b = y1 - a * x1

    ccsfile = K0file.copy()
    ccsfile.index = (a * ccsfile.index + b).round(2)
    ccsfile.index.name = 'CCS'
    return ccsfile


def read_xy(folder):
    """Filename formats (detected per file):
        7+_30CE_45 -> charge _ CE _ d6
        7+_45_1    -> charge _ d6 _ replicate number (no CE)
    Files with the same charge/CE/d6 (replicates) are averaged on the rounded 1/K0
    axis; a 1/K0 missing in one replicate counts as 0 intensity.
    """
    folder = Path(folder)
    filelist = list(folder.rglob('*.xy'))
    if not filelist:
        raise ValueError(f'no xy file found in the folder {folder}')

    groups = {}  # (charge, ce, d6) -> list of spectra (one per replicate file)
    for f in filelist:
        m_ce = re.search(r'(\d+\+)_(\d+CE)_(\d+)', f.name)
        m_rep = re.search(r'(\d+\+)_(\d+)_(\d+)', f.name)
        if m_ce:
            charge_state, ce, d6 = m_ce.groups()
        elif m_rep:
            charge_state, d6, _rep = m_rep.groups()
            ce = ''
        else:
            raise ValueError(f'Filename {f.name} does not match 7+_30CE_45 or 7+_45_1')

        spec = pd.read_csv(f, sep=' ', header=None, names=['1/K0', 'I'])
        spec['1/K0'] = spec['1/K0'].round(3)
        spec = spec.groupby('1/K0')['I'].mean()
        groups.setdefault((charge_state, ce, int(d6)), []).append(spec)

    xyfiles = []
    charge = []
    nCE = []
    for (charge_state, ce, d6), specs in sorted(groups.items()):
        avg = pd.concat(specs, axis=1).fillna(0).mean(axis=1)
        K0file = avg.to_frame(d6)
        K0file.index.name = '1/K0'
        xyfiles.append(ccs_cal(K0file, charge_state, folder))
        charge.append(charge_state)
        nCE.append(ce)
        print(f'{charge_state} CE={ce or "-"} d6={d6}: averaged {len(specs)} file(s)')

    return xyfiles, charge, nCE


def tag(c, ce):
    return f'{c}_{ce}' if ce else str(c)


def combineCIU(xyfiles, charge, nCE, folder):
    bin_width = 3
    charge = pd.Series(charge)
    nCE = pd.Series(nCE)

    # create a combined_df for each charge state and nCE condition, showing varied d6 values in columns
    for c, ce in set(zip(charge, nCE)):
        idx = charge[(charge == c) & (nCE == ce)].index
        combined_df = pd.concat([xyfiles[i] for i in idx], axis=1)
        combined_df.index = (combined_df.index / bin_width).round(0) * bin_width
        combined_df = combined_df.groupby(level=0).mean()
        combined_df = combined_df.T.groupby(level=0).mean().T.sort_index().fillna(0)
        combined_df.to_csv(f'{folder}\\CIU_{tag(c, ce)}_raw.csv', index=True, sep=',', header=True)
        print(f'Combined CIU data for {tag(c, ce)}')

    # create a combined_df2 for each d6 value, showing varied charge state and nCE conditions in columns
    # only for data with CE information; files without CE are skipped here
    ce_idx = [i for i in range(len(xyfiles)) if nCE[i] != '']
    all_d6 = sorted({col for i in ce_idx for col in xyfiles[i].columns})
    for d6 in all_d6:
        pieces = [xyfiles[i][[d6]].rename(columns={d6: tag(charge[i], nCE[i])})
                  for i in ce_idx if d6 in xyfiles[i].columns]
        combined_df2 = pd.concat(pieces, axis=1)
        combined_df2.index = (combined_df2.index / bin_width).round(0) * bin_width
        combined_df2 = combined_df2.groupby(level=0).mean()
        combined_df2 = combined_df2.T.groupby(level=0).mean().T.sort_index()
        combined_df2 = combined_df2.div(combined_df2.max(axis=0), axis=1)
        combined_df2.to_excel(f'{folder}\\CIU_{d6}.xlsx', index=True, header=True)
        print(f'Combined CIU data for d6 {d6}')

folder = r"Z:\Current student data\hr8758\submicron\20261215\BLG"
xyfiles, charge, nCE = read_xy(folder)
combineCIU(xyfiles, charge, nCE, folder)

