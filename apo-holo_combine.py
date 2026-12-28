from pathlib import Path
import pandas as pd

# find all MS-TAFI_results files and combine those with the same name but end with _apo or _holo
def combine_apo_holo(folder):
    src = Path(folder)
    apo_files = list(src.rglob("*_apo.xlsx"))
    for f in apo_files:
        holo_file = f.with_name(f.name.replace("_apo.xlsx", "_holo.xlsx"))
        if holo_file.exists():
            df_apo = pd.read_excel(f, header=0).loc[:, ["ion type", "position", "TIC adjusted Intensity", "Raw Intensity"]]
            df_holo = pd.read_excel(holo_file, header=0).loc[:, ["ion type", "position", "TIC adjusted Intensity", "Raw Intensity"]]
            combined_df = pd.concat([df_apo, df_holo])
            combined_df = combined_df.groupby(["ion type", "position"], as_index=False).sum()
            combined_df.to_excel(src / (f.name.replace("_apo.xlsx", ".xlsx")), index=False)
        else:
            new_name = f.with_name(f.name.replace("_apo.xlsx", ".xlsx"))
            f.rename(new_name)
    print(f'processed {len(apo_files)} files')

folder = r"Z:\Current student data\hr8758\native neg\20261010_PTCR-CIU-UVPD\tafi-isodec"
combine_apo_holo(folder)



