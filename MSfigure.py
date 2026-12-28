import numpy as np
import pandas as pd
import plotly.graph_objects as go
from pathlib import Path
from pyRawMSDataReader.RawFileReader import RawFileReader

def MS_figure(FOLDER, FILE, MSrange, EXrange, Fold):
    raw = RawFileReader(Path(FOLDER, FILE))
    mz, intensity = raw.GetProfileMassListFromScanNum(raw.FirstSpectrumNumber)
    NL = raw.GetBasePeakForScanNum(raw.FirstSpectrumNumber)
    df = pd.DataFrame({"mz": mz, "intensity": intensity})

    if MSrange == [0,0]:
        MSrange = [raw.LowMass, raw.HighMass]
    else:
        MSrange = MSrange
    df = df[(df["mz"] >= MSrange[0]) & (df["mz"] <= MSrange[1])]
    df["rel_int"] = df["intensity"] / df["intensity"].max()

    # Expansion range
    if Fold != 0 and EXrange != [0,0]:
        df["rel_int"] = np.where((df["mz"] > EXrange[0]) & (df["mz"] < EXrange[1]), 
                                 df["rel_int"].multiply(Fold), 
                                 df["rel_int"])

    # Plotly line spectrum
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=df["mz"].values,
                             y=df["rel_int"].values,
                             mode="lines", line=dict(width=1, color="black"), showlegend=False))

    step = 500 if (MSrange[1] - MSrange[0]) > 1000 else 200
    xticks = np.arange(MSrange[0], MSrange[1] + step, step)

    fig.update_layout(xaxis=dict(range=[MSrange[0], MSrange[1]], tickvals=xticks, showgrid=False),
                      yaxis=dict(tickformat="0%", range=[0, 1.05], showgrid=False),
                      template="simple_white", margin=dict(t=20, l=10, r=30, b=20), height=120, width=400)

    # Expansion annotation
    if Fold != 0 and EXrange != [0,0]:
        fig.add_shape(type="line",
                      x0=EXrange[0], x1=EXrange[1],
                      y0=0.82, y1=0.82,
                      line=dict(dash="dash", width=1, color="black"))
        fig.add_annotation(x=(EXrange[0] + EXrange[1]) / 2,
                           y=0.9,
                           text=f"x{Fold}",
                           showarrow=False,
                           font=dict(size=14))

    # Save output
    OUTPUT = FILE.replace(".raw", "") + ".jpg"
    fig.write_image(Path(FOLDER, OUTPUT), width=500, height=180, scale=2)
    fig.data = []
    print(f'Saved figure: {OUTPUT} \nNL: {NL}')


# draw_all
def draw_all(FOLDER, pattern, MSrange, EXrange, Fold):
    src = Path(FOLDER)
    files = list(src.rglob(pattern))
    for f in files :
        MS_figure(FOLDER, f, MSrange, EXrange[1], Fold)

# Example usage
FOLDER = r"Z:\Current student data\hr8758\native neg\20260925"
MSrange = [1000,3000]          # use mass range of the spectrum if set to 0
EXrange = [500,2700]
Fold = 0                   # no expansion if set to 0
FILE = r"10uM Cytc_AA_MS1_100avg.raw"
MS_figure(FOLDER, FILE, MSrange, EXrange, Fold)

# plot all .raw file with certain file name pattern
# pattern = "*UVPD*"
# draw_all(FOLDER, pattern, MSrange, EXrange, Fold)
