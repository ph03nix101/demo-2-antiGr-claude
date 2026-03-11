"""
Molecular Driver Dashboard — SAPCS Capstone Project
====================================================
Main application entry point with sidebar navigation and page routing.
"""

import streamlit as st
import pathlib
from data_generator import generate_all_data

# ---------------------------------------------------------------------------
# Page config (must be first Streamlit call)
# ---------------------------------------------------------------------------
st.set_page_config(
    page_title="SAPCS Molecular Driver Dashboard",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)

# ---------------------------------------------------------------------------
# Load custom CSS
# ---------------------------------------------------------------------------
css_path = pathlib.Path(__file__).parent / "assets" / "custom.css"
if css_path.exists():
    st.markdown(f"<style>{css_path.read_text()}</style>", unsafe_allow_html=True)

# ---------------------------------------------------------------------------
# Cache data generation
# ---------------------------------------------------------------------------
@st.cache_data(show_spinner="Generating synthetic genomic data …")
def load_data():
    return generate_all_data()

data = load_data()

# ---------------------------------------------------------------------------
# Sidebar navigation
# ---------------------------------------------------------------------------
PAGES = {
    "🏠  Cohort Overview":        "overview",
    "🧬  Driver Mutations":       "driver_mutations",
    "🔬  Oncogenic Subtypes":     "oncogenic_subtypes",
    "📊  Mutational Signatures":  "mutational_signatures",
    "🛤️  Pathway Analysis":       "pathway_analysis",
    "⚠️  Disease Aggressiveness": "aggressiveness",
}

with st.sidebar:
    st.markdown("""
    <div style="text-align:center; padding: 1.2rem 0 0.8rem 0;">
        <span style="font-size:2.4rem;">🧬</span>
        <h2 style="margin:0.3rem 0 0 0; font-size:1.15rem; font-weight:800;
                    background: linear-gradient(135deg, #00d4aa, #7c4dff);
                    -webkit-background-clip: text; -webkit-text-fill-color: transparent;">
            SAPCS Molecular<br>Driver Dashboard
        </h2>
        <p style="color:#8892a4; font-size:0.72rem; margin:0.3rem 0 0 0;
                  text-transform:uppercase; letter-spacing:0.08em;">
            Capstone Demo • MIT807
        </p>
    </div>
    """, unsafe_allow_html=True)

    st.markdown("<hr style='border:none;border-top:1px solid rgba(255,255,255,0.08);margin:0.8rem 0;'>",
                unsafe_allow_html=True)

    selected = st.radio(
        "Navigation",
        list(PAGES.keys()),
        label_visibility="collapsed",
    )

    # Sidebar footer
    st.markdown("<hr style='border:none;border-top:1px solid rgba(255,255,255,0.08);margin:1rem 0 0.8rem 0;'>",
                unsafe_allow_html=True)
    st.markdown(f"""
    <div style="text-align:center; padding:0.5rem 0;">
        <span class="pulse-dot"></span>
        <span style="color:#8892a4; font-size:0.75rem;">
            {data['clinical'].shape[0]} Patients Loaded
        </span>
        <br>
        <span style="color:#555; font-size:0.65rem; margin-top:0.3rem; display:inline-block;">
            Synthetic Demo Data v1.0
        </span>
    </div>
    """, unsafe_allow_html=True)


# ---------------------------------------------------------------------------
# Page routing
# ---------------------------------------------------------------------------
page_key = PAGES[selected]

if page_key == "overview":
    from pages_module.overview import render
elif page_key == "driver_mutations":
    from pages_module.driver_mutations import render
elif page_key == "oncogenic_subtypes":
    from pages_module.oncogenic_subtypes import render
elif page_key == "mutational_signatures":
    from pages_module.mutational_signatures import render
elif page_key == "pathway_analysis":
    from pages_module.pathway_analysis import render
elif page_key == "aggressiveness":
    from pages_module.aggressiveness import render

render(data)
