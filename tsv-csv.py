from pathlib import Path
import pandas as pd
import csv
import sys


def convert_tsvs_to_csv(folder):
    src = Path(folder)
    tsv_files = list(src.rglob("*.tsv"))

    written = []
    for f in tsv_files:
        df = pd.read_csv(f, sep="\t", dtype=str)

        df["Mass"] = pd.to_numeric(df.get("Monoisotopic Mass"))
        df["Intensity"] = pd.to_numeric(df.get("Abundance"))

        out_df = df.loc[:, ["Mass", "Intensity"]]
        csv_file = src / f.with_suffix(".csv").name
        out_df.to_csv(csv_file, index=False, quoting=csv.QUOTE_MINIMAL)
        written.append(str(csv_file))
    print(f'processed {len(written)} files')

    return written


folder = r"Z:\Current student data\hr8758\CDMS\20261022\isodec"
created = convert_tsvs_to_csv(folder)

