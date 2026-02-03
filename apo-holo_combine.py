from pathlib import Path
import pandas as pd

# find all MS-TAFI_results files and combine those with the same name but end with _apo or _holo
def combine_apo_holo(folder):
    src = Path(folder)
    holo_files = list(src.rglob("*_holo.xlsx"))
    for f in holo_files:
        apo_file = f.with_name(f.stem.replace("_holo", "_apo") + f.suffix)
        if apo_file:
            df_holo = pd.read_excel(f, header=0).loc[:, ["ion type", "position", "TIC adjusted Intensity"]]
            df_apo = pd.read_excel(apo_file, header=0).loc[:, ["ion type", "position", "TIC adjusted Intensity"]]
            combined_df = pd.concat([df_apo, df_holo])
            combined_df = combined_df.groupby(["ion type", "position"], as_index=False).sum()
            combined_df.to_excel(src / (f.stem.replace("_holo", "") + f.suffix), index=False)
    print(f'processed {len(holo_files)} files')

folder = r"Z:\Current student data\hr8758\native neg\20260121"
combine_apo_holo(folder)



