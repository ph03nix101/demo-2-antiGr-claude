"""
Pathway Analysis Page
=====================
Pathway enrichment, pathway × gene heatmap, grade comparison, drill-down.
"""

import streamlit as st
import plotly.express as px
import plotly.graph_objects as go
import pandas as pd
import numpy as np

from data_generator import PATHWAYS

PLOT_TEMPLATE = "plotly_dark"
ACCENT = "#00d4aa"
GRADE_COLORS = {1: "#2ecc71", 2: "#3498db", 3: "#f1c40f", 4: "#e67e22", 5: "#e74c3c"}

PATHWAY_COLORS = [
    "#00d4aa", "#7c4dff", "#ff6b6b", "#ffd93d",
    "#45b7d1", "#96ceb4", "#d4a574", "#c39bd3",
]


def render(data: dict):
    clinical = data["clinical"]
    pathway_patient = data["pathway_patient"]
    pathway_enrichment = data["pathway_enrichment"]
    mutations = data["mutations"]

    st.markdown("""
    <div class="page-header">
        <h1>🛤️ Pathway Analysis</h1>
        <p>Enriched signaling pathways and their alteration landscape across the cohort</p>
    </div>
    """, unsafe_allow_html=True)

    # ── KPI Row ────────────────────────────────────────────────────────
    top_pathway = pathway_enrichment.iloc[0]
    mean_alt = pathway_enrichment["Alteration_Frequency"].mean()
    n_sig = (pathway_enrichment["P_Value"] < 0.05).sum()

    col1, col2, col3 = st.columns(3)
    with col1:
        st.markdown(f"""
        <div class="metric-card">
            <div class="metric-label">Most Enriched Pathway</div>
            <div class="metric-value" style="font-size:1.4rem;">{top_pathway['Pathway']}</div>
            <div class="metric-delta">p = {top_pathway['P_Value']:.2e}</div>
        </div>""", unsafe_allow_html=True)
    with col2:
        st.markdown(f"""
        <div class="metric-card">
            <div class="metric-label">Mean Alteration Rate</div>
            <div class="metric-value">{mean_alt:.0%}</div>
            <div class="metric-delta">across all pathways</div>
        </div>""", unsafe_allow_html=True)
    with col3:
        st.markdown(f"""
        <div class="metric-card">
            <div class="metric-label">Significant Pathways</div>
            <div class="metric-value">{n_sig} / {len(pathway_enrichment)}</div>
            <div class="metric-delta">p &lt; 0.05</div>
        </div>""", unsafe_allow_html=True)

    st.markdown("<div style='height:1rem'></div>", unsafe_allow_html=True)

    # ── Enrichment bar chart ───────────────────────────────────────────
    col_a, col_b = st.columns([3, 2])

    with col_a:
        st.markdown('<div class="section-card"><h3>Pathway Enrichment (−log₁₀ p-value)</h3>',
                    unsafe_allow_html=True)
        pe = pathway_enrichment.sort_values("Neg_Log10_P", ascending=True)
        sig_mask = pe["P_Value"] < 0.05
        colors = [ACCENT if s else "#8892a4" for s in sig_mask]

        fig = go.Figure(go.Bar(
            y=pe["Pathway"],
            x=pe["Neg_Log10_P"],
            orientation="h",
            marker=dict(color=colors, line=dict(width=0)),
            text=[f"{v:.1f}" for v in pe["Neg_Log10_P"]],
            textposition="outside",
            textfont=dict(color="#e0e0e0", size=11),
        ))
        # Add significance threshold
        fig.add_vline(x=-np.log10(0.05), line=dict(color="#e74c3c", width=1.5, dash="dash"))
        fig.add_annotation(x=-np.log10(0.05) + 0.3, y=len(pe) - 0.5,
                          text="p=0.05", font=dict(color="#e74c3c", size=10),
                          showarrow=False)

        fig.update_layout(
            template=PLOT_TEMPLATE,
            paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
            height=400, margin=dict(l=150, r=60, t=10, b=40),
            xaxis=dict(title="−log₁₀(p-value)", gridcolor="rgba(255,255,255,0.06)"),
            yaxis=dict(title=""),
        )
        st.plotly_chart(fig, use_container_width=True)
        st.markdown('</div>', unsafe_allow_html=True)

    with col_b:
        st.markdown('<div class="section-card"><h3>Alteration Frequency</h3>', unsafe_allow_html=True)
        pe_sorted = pathway_enrichment.sort_values("Alteration_Frequency", ascending=True)
        fig = go.Figure(go.Bar(
            y=pe_sorted["Pathway"],
            x=pe_sorted["Alteration_Frequency"] * 100,
            orientation="h",
            marker=dict(
                color=np.linspace(0, 1, len(pe_sorted)),
                colorscale=[[0, "#7c4dff"], [1, "#00d4aa"]],
                line=dict(width=0),
            ),
            text=[f"{v:.0f}%" for v in pe_sorted["Alteration_Frequency"] * 100],
            textposition="outside",
            textfont=dict(color="#e0e0e0", size=11),
        ))
        fig.update_layout(
            template=PLOT_TEMPLATE,
            paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
            height=400, margin=dict(l=150, r=50, t=10, b=40),
            xaxis=dict(title="Altered (%)", gridcolor="rgba(255,255,255,0.06)"),
            yaxis=dict(title=""),
        )
        st.plotly_chart(fig, use_container_width=True)
        st.markdown('</div>', unsafe_allow_html=True)

    # ── Pathway × Gene heatmap ─────────────────────────────────────────
    st.markdown('<div class="section-card"><h3>Pathway–Gene Mapping</h3>', unsafe_allow_html=True)

    all_genes = sorted(set(g for genes in PATHWAYS.values() for g in genes))
    pathway_names = list(PATHWAYS.keys())

    matrix = []
    for pathway in pathway_names:
        row = [1 if gene in PATHWAYS[pathway] else 0 for gene in all_genes]
        matrix.append(row)

    fig = go.Figure(go.Heatmap(
        z=matrix,
        x=all_genes,
        y=pathway_names,
        colorscale=[[0, "#1a1f2e"], [1, "#00d4aa"]],
        showscale=False,
        hovertemplate="Gene: %{x}<br>Pathway: %{y}<extra></extra>",
        xgap=2, ygap=2,
    ))
    fig.update_layout(
        template=PLOT_TEMPLATE,
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        height=350, margin=dict(l=160, r=20, t=10, b=60),
        xaxis=dict(tickangle=-45),
        yaxis=dict(autorange="reversed"),
    )
    st.plotly_chart(fig, use_container_width=True)
    st.markdown('</div>', unsafe_allow_html=True)

    # ── Pathway alteration by Grade Group ──────────────────────────────
    st.markdown('<div class="section-card"><h3>Pathway Alterations by ISUP Grade Group</h3>',
                unsafe_allow_html=True)

    pw_grade = pathway_patient.merge(clinical[["Patient_ID", "ISUP_Grade_Group"]], on="Patient_ID")
    heatmap_data = pw_grade.groupby(["Pathway", "ISUP_Grade_Group"])["Altered"].mean().unstack(fill_value=0) * 100

    fig = go.Figure(go.Heatmap(
        z=heatmap_data.values,
        x=[f"Grade {g}" for g in heatmap_data.columns],
        y=heatmap_data.index.tolist(),
        colorscale=[[0, "#0e1117"], [0.5, "#7c4dff"], [1, "#ff6b6b"]],
        hovertemplate="Pathway: %{y}<br>%{x}<br>Altered: %{z:.1f}%<extra></extra>",
        colorbar=dict(title="Altered %", titlefont=dict(color="#e0e0e0"),
                      tickfont=dict(color="#e0e0e0")),
        xgap=3, ygap=3,
    ))

    # Add text annotations
    annotations = []
    for i, pathway in enumerate(heatmap_data.index):
        for j, grade in enumerate(heatmap_data.columns):
            val = heatmap_data.iloc[i, j]
            annotations.append(dict(
                x=f"Grade {grade}", y=pathway,
                text=f"{val:.0f}%",
                showarrow=False, font=dict(size=10, color="#e0e0e0"),
            ))

    fig.update_layout(
        template=PLOT_TEMPLATE,
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        height=380, margin=dict(l=160, r=20, t=10, b=40),
        annotations=annotations,
        yaxis=dict(autorange="reversed"),
    )
    st.plotly_chart(fig, use_container_width=True)
    st.markdown('</div>', unsafe_allow_html=True)

    # ── Interactive drill-down ─────────────────────────────────────────
    st.markdown('<div class="section-card"><h3>🔍 Pathway Drill-Down</h3>', unsafe_allow_html=True)

    selected_pathway = st.selectbox("Select a pathway to explore", list(PATHWAYS.keys()))
    pathway_genes = PATHWAYS[selected_pathway]

    # Show gene-level mutation frequency for this pathway
    pathway_muts = mutations[mutations["Gene"].isin(pathway_genes)]
    gene_freq = pathway_muts["Gene"].value_counts()

    col_x, col_y = st.columns(2)
    with col_x:
        fig = go.Figure(go.Bar(
            x=gene_freq.index,
            y=gene_freq.values,
            marker=dict(color=ACCENT, line=dict(width=0)),
            text=gene_freq.values,
            textposition="outside",
            textfont=dict(color="#e0e0e0"),
        ))
        fig.update_layout(
            template=PLOT_TEMPLATE,
            paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
            height=280, margin=dict(l=40, r=20, t=10, b=40),
            yaxis=dict(title="Mutation Count", gridcolor="rgba(255,255,255,0.06)"),
            xaxis=dict(title=""),
        )
        st.plotly_chart(fig, use_container_width=True)

    with col_y:
        # Show variant type breakdown
        if not pathway_muts.empty:
            var_counts = pathway_muts["Variant_Type"].value_counts()
            fig = go.Figure(go.Pie(
                labels=var_counts.index,
                values=var_counts.values,
                hole=0.5,
                marker=dict(colors=["#3498db", "#e74c3c", "#f39c12", "#9b59b6", "#1abc9c"]),
                textinfo="label+percent",
                textfont=dict(size=11, color="#e0e0e0"),
            ))
            fig.update_layout(
                template=PLOT_TEMPLATE,
                paper_bgcolor="rgba(0,0,0,0)",
                height=280, margin=dict(l=10, r=10, t=10, b=10),
                showlegend=False,
            )
            st.plotly_chart(fig, use_container_width=True)
        else:
            st.info("No mutations found in pathway genes.")
    st.markdown('</div>', unsafe_allow_html=True)
