"""Blast furnace model: interactive app.

Run from the project folder:
    streamlit run app/streamlit_app.py

Four pages: the three-panel model page (app/simple.py: inputs, 2D furnace, results), the check against the
journal (app/validation.py), the design of a furnace for a given hot metal (app/design.py) and the page with all sliders and options (app/details.py).
"""
from __future__ import annotations

import sys
from pathlib import Path

import streamlit as st

APP = Path(__file__).resolve().parent
for p in (str(APP.parent), str(APP)):
    if p not in sys.path:
        sys.path.insert(0, p)

st.set_page_config(page_title="Blast Furnace Simulator", layout="wide")
for k in list(st.session_state):        # keep the inputs of the model page while the other page is open
    if str(k).startswith("in_"):
        st.session_state[k] = st.session_state[k]

page = st.navigation([st.Page("simple.py", title="Model", default=True),
                      st.Page("validation.py", title="Validation"),
                      st.Page("design.py", title="Design", url_path="design"),
                      st.Page("details.py", title="Details")], position="top")
st.markdown('<div style="line-height:1.15"><div style="font-size:1.45rem;font-weight:700">Blast Furnace Simulator</div>'
            '<div style="font-size:.8rem;font-weight:300;color:#666">Mathematical Model</div></div>', unsafe_allow_html=True)
page.run()
