"""
Driver Mutations Page
=====================
Oncoplot, top mutated genes, variant classification, and waterfall plot.
"""

import streamlit as st
import plotly.express as px
import plotly.graph_objects as go
import pandas as pd
import numpy as np


PLOT_TEMPLATE = "plotly_dark"
ACCENT = "#00d4aa"

VARIANT_COLORS = {
    "Missense":      "#3498db",
    "Nonsense":      "#e74c3c",
    "Frameshift":    "#f39c12",
    "Splice Site":   "#9b59b6",
    "In-frame Del":  "#1abc9c",
    "Wild Type":     "#1a1f2e",
}


def render(data: dict):
    clinical = data["clinical"]
    mutations = data["mutations"]

    st.markdown("""
    <div class="page-header">
        <h1>🧬 Driver Mutations</h1>
        <p>Somatic driver mutation landscape across the SAPCS cohort</p>
    </div>
    """, unsafe_allow_html=True)

    # ── Oncoplot ───────────────────────────────────────────────────────
    st.markdown('<div class="section-card"><h3>Oncoplot — Gene × Patient Mutation Landscape</h3>', unsafe_allow_html=True)

    # Build matrix: gene x patient with variant type
    all_patients = clinical["Patient_ID"].tolist()
    genes_sorted = mutations["Gene"].value_counts().index.tolist()

    # Create pivot with first variant type per gene-patient
    pivot = mutations.pivot_table(
        index="Gene", columns="Patient_ID", values="Variant_Type",
        aggfunc="first",
    ).reindex(index=genes_sorted, columns=all_patients).fillna("Wild Type")

    # Sort patients by total mutation count (descending)
    patient_mut_count = mutations.groupby("Patient_ID").size()
    sorted_patients = patient_mut_count.reindex(all_patients, fill_value=0).sort_values(ascending=False).index.tolist()
    pivot = pivot[sorted_patients]

    # Map variant types to numeric for heatmap
    variant_list = ["Wild Type", "Missense", "Nonsense", "Frameshift", "Splice Site", "In-frame Del"]
    color_scale = [
        [0.0, "#1a1f2e"], [0.17, "#1a1f2e"],     # Wild Type
        [0.17, "#3498db"], [0.34, "#3498db"],      # Missense
        [0.34, "#e74c3c"], [0.51, "#e74c3c"],      # Nonsense
        [0.51, "#f39c12"], [0.68, "#f39c12"],      # Frameshift
        [0.68, "#9b59b6"], [0.85, "#9b59b6"],      # Splice Site
        [0.85, "#1abc9c"], [1.0, "#1abc9c"],       # In-frame Del
    ]
    numeric_map = {v: i for i, v in enumerate(variant_list)}
    heatmap_data = pivot.replace(numeric_map).values.astype(float)

    # Custom hover text
    hover_text = []
    for gene_idx, gene in enumerate(genes_sorted):
        row_texts = []
        for pat in sorted_patients:
            vtype = pivot.loc[gene, pat]
            row_texts.append(f"Patient: {pat}<br>Gene: {gene}<br>Variant: {vtype}")
        hover_text.append(row_texts)

    fig = go.Figure(go.Heatmap(
        z=heatmap_data,
        x=sorted_patients,
        y=genes_sorted,
        colorscale=color_scale,
        zmin=0, zmax=5,
        showscale=False,
        hovertext=hover_text,
        hoverinfo="text",
        xgap=1, ygap=1,
    ))
    fig.update_layout(
        template=PLOT_TEMPLATE,
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        height=500,
        margin=dict(l=80, r=20, t=30, b=60),
        xaxis=dict(title="Patients", showticklabels=False),
        yaxis=dict(title="", autorange="reversed"),
    )

    # Add legend as annotations
    for i, vtype in enumerate(variant_list[1:]):  # skip Wild Type
        fig.add_trace(go.Scatter(
            x=[None], y=[None], mode="markers",
            marker=dict(size=12, color=VARIANT_COLORS[vtype], symbol="square"),
            name=vtype,
            showlegend=True,
        ))
    fig.update_layout(legend=dict(
        orientation="h", yanchor="bottom", y=-0.18, xanchor="center", x=0.5,
        font=dict(size=11, color="#e0e0e0"),
    ))

    st.plotly_chart(fig, use_container_width=True)
    st.markdown('</div>', unsafe_allow_html=True)

    # ── Row 2: Top genes + Variant classification ──────────────────────
    col_a, col_b = st.columns(2)

    with col_a:
        st.markdown('<div class="section-card"><h3>Top 20 Mutated Genes</h3>', unsafe_allow_html=True)
        gene_freq = mutations["Gene"].value_counts().head(20)
        total = len(clinical)
        fig = go.Figure(go.Bar(
            y=gene_freq.index[::-1],
            x=(gene_freq.values[::-1] / total * 100),
            orientation="h",
            marker=dict(
                color=np.linspace(0, 1, 20),
                colorscale=[[0, "#7c4dff"], [1, "#00d4aa"]],
                line=dict(width=0),
            ),
            text=[f"{v/total*100:.0f}%" for v in gene_freq.values[::-1]],
            textposition="outside",
            textfont=dict(color="#e0e0e0", size=11),
        ))
        fig.update_layout(
            template=PLOT_TEMPLATE,
            paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
            height=480, margin=dict(l=80, r=60, t=10, b=40),
            xaxis=dict(title="Alteration Frequency (%)", gridcolor="rgba(255,255,255,0.06)"),
            yaxis=dict(title=""),
        )
        st.plotly_chart(fig, use_container_width=True)
        st.markdown('</div>', unsafe_allow_html=True)

    with col_b:
        st.markdown('<div class="section-card"><h3>Variant Classification</h3>', unsafe_allow_html=True)
        var_counts = mutations["Variant_Type"].value_counts()
        colors = [VARIANT_COLORS.get(v, "#888") for v in var_counts.index]
        fig = go.Figure(go.Pie(
            labels=var_counts.index,
            values=var_counts.values,
            hole=0.5,
            marker=dict(colors=colors),
            textinfo="label+percent",
            textfont=dict(size=12, color="#e0e0e0"),
            pull=[0.03] * len(var_counts),
        ))
        fig.update_layout(
            template=PLOT_TEMPLATE,
            paper_bgcolor="rgba(0,0,0,0)",
            height=480, margin=dict(l=20, r=20, t=10, b=20),
            showlegend=False,
        )
        st.plotly_chart(fig, use_container_width=True)

        # summary stats
        st.markdown(f"""
        <div style="text-align:center; padding: 0.5rem 0;">
            <span class="stat-badge">Total variants: {len(mutations):,}</span>
            &nbsp;&nbsp;
            <span class="stat-badge">Avg per patient: {len(mutations)/len(clinical):.1f}</span>
        </div>
        """, unsafe_allow_html=True)
        st.markdown('</div>', unsafe_allow_html=True)

    # ── Waterfall: mutation count per patient ──────────────────────────
    st.markdown('<div class="section-card"><h3>Per-Patient Mutation Count (Waterfall)</h3>', unsafe_allow_html=True)

    mut_per_patient = mutations.groupby("Patient_ID").size().reindex(
        clinical["Patient_ID"], fill_value=0
    ).sort_values(ascending=False).reset_index()
    mut_per_patient.columns = ["Patient_ID", "Count"]

    # Color by grade group
    grade_map = clinical.set_index("Patient_ID")["ISUP_Grade_Group"]
    mut_per_patient["Grade"] = mut_per_patient["Patient_ID"].map(grade_map)
    grade_colors = {1: "#2ecc71", 2: "#3498db", 3: "#f1c40f", 4: "#e67e22", 5: "#e74c3c"}
    mut_per_patient["Color"] = mut_per_patient["Grade"].map(grade_colors)

    fig = go.Figure(go.Bar(
        x=list(range(len(mut_per_patient))),
        y=mut_per_patient["Count"],
        marker=dict(color=mut_per_patient["Color"], line=dict(width=0)),
        hovertext=[f"{r.Patient_ID}<br>Mutations: {r.Count}<br>Grade: {r.Grade}"
                   for _, r in mut_per_patient.iterrows()],
        hoverinfo="text",
    ))

    # Legend traces for grade groups
    for grade, color in grade_colors.items():
        fig.add_trace(go.Scatter(
            x=[None], y=[None], mode="markers",
            marker=dict(size=10, color=color, symbol="square"),
            name=f"Grade {grade}", showlegend=True,
        ))

    fig.update_layout(
        template=PLOT_TEMPLATE,
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        height=320, margin=dict(l=50, r=20, t=10, b=40),
        xaxis=dict(title="Patients (sorted by mutation count)", showticklabels=False),
        yaxis=dict(title="Mutation Count", gridcolor="rgba(255,255,255,0.06)"),
        legend=dict(orientation="h", yanchor="bottom", y=-0.22, xanchor="center", x=0.5,
                    font=dict(size=11, color="#e0e0e0")),
        showlegend=True,
    )
    st.plotly_chart(fig, use_container_width=True)
    st.markdown('</div>', unsafe_allow_html=True)
