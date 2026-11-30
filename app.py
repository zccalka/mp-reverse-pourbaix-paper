"""Minimal interactive reverse Pourbaix heatmap (crystal_toolkit + Dash).

Usage: python app.py [path/to/reverse_pourbaix_heatmap.parquet], then open http://127.0.0.1:8050
"""

import sys

import dash
import pandas as pd
from dash import html

import crystal_toolkit.components as ctc

path = sys.argv[1] if len(sys.argv) > 1 else "reverse_pourbaix_heatmap.parquet"

heatmap = ctc.ReversePourbaixDiagramComponent.load_heatmap_data(pd.read_parquet(path))
rpd = ctc.ReversePourbaixDiagramComponent(id="rpd", default_data=heatmap)

app = dash.Dash()
ctc.register_crystal_toolkit(app, layout=html.Div([rpd.layout()], style={"maxWidth": "900px", "margin": "2em auto"}))

if __name__ == "__main__":
    app.run(port=8050)
