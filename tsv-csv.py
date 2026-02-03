from pathlib import Path
import pandas as pd
import csv
import sys


def convert_tsvs_to_csv(folder):
    src = Path(folder)
    tsv_files = list(src.rglob("*.tsv"))

    written = []
    for f in tsv_files:
        try:
            df = pd.read_csv(f, sep="\t", dtype=str)
        except Exception:
            # fallback for odd encodings or parsers
            df = pd.read_table(f, dtype=str)

        # Create numeric columns, coercing non-numeric to NaN (like as.numeric in R)
        df["Mass"] = pd.to_numeric(df.get("Monoisotopic Mass"), errors="coerce")
        df["Intensity"] = pd.to_numeric(df.get("Abundance"), errors="coerce")

        # Select only Mass and Intensity columns
        out_df = df.loc[:, ["Mass", "Intensity"]]

        csv_file = src / f.with_suffix(".csv").name
        out_df.to_csv(csv_file, index=False, quoting=csv.QUOTE_MINIMAL)
        written.append(str(csv_file))

    return written


folder = r"Z:\Current student data\hr8758\Crown\20250113"
created = convert_tsvs_to_csv(folder)

