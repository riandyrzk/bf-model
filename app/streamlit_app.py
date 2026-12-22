"""Blast furnace model: interactive app.

Run from the project folder:
    streamlit run app/streamlit_app.py

Two pages: the three-panel model page (app/simple.py: inputs, 2D furnace, results) and the page with all
sliders, options and validation plots (app/details.py).
"""
from __future__ import annotations

import sys
from pathlib import Path

import streamlit as st

APP = Path(__file__).resolve().parent
for p in (str(APP.parent), str(APP)):
    if p not in sys.path:
        sys.path.insert(0, p)

st.set_page_config(page_title="Blast furnace model", layout="wide")
for k in list(st.session_state):        # keep the inputs of the model page while the other page is open
    if str(k).startswith("in_"):
        st.session_state[k] = st.session_state[k]

st.navigation([st.Page("simple.py", title="Model", default=True),
               st.Page("details.py", title="Details and validation")], position="top").run()
