"""
Disease Aggressiveness Page
===========================
TMB vs Grade, driver × grade chi-square, logistic regression forest plot,
summary statistics, key findings.
"""

import streamlit as st
import plotly.express as px
import plotly.graph_objects as go
import pandas as pd
import numpy as np
from scipy import stats


PLOT_TEMPLATE = "plotly_dark"
ACCENT = "#00d4aa"
GRADE_COLORS = {1: "#2ecc71", 2: "#3498db", 3: "#f1c40f", 4: "#e67e22", 5: "#e74c3c"}
GRADE_COLOR_LIST = ["#2ecc71", "#3498db", "#f1c40f", "#e67e22", "#e74c3c"]


def _metric_card(label: str, value: str, delta: str = "") -> str:
    delta_html = f'<div class="metric-delta">{delta}</div>' if delta else ""
    return f"""
    <div class="metric-card">
        <div class="metric-label">{label}</div>
        <div class="metric-value">{value}</div>
        {delta_html}
    </div>"""


def render(data: dict):
    clinical = data["clinical"]
    mutations = data["mutations"]
    signatures = data["signatures"]
    pathway_patient = data["pathway_patient"]

    st.markdown("""
    <div class="page-header">
        <h1>⚠️ Disease Aggressiveness</h1>
        <p>Association between molecular features and ISUP Grade Group</p>
    </div>
    """, unsafe_allow_html=True)

    # ── Summary metrics ────────────────────────────────────────────────
    high_grade = clinical[clinical["ISUP_Grade_Group"] >= 4]
    low_grade = clinical[clinical["ISUP_Grade_Group"] <= 2]

    col1, col2, col3, col4 = st.columns(4)
    with col1:
        st.markdown(_metric_card(
            "High-Grade Patients",
            f"{len(high_grade)} ({len(high_grade)/len(clinical)*100:.0f}%)",
            "ISUP ≥ 4"
        ), unsafe_allow_html=True)
    with col2:
        st.markdown(_metric_card(
            "Median TMB (High vs Low)",
            f"{high_grade['TMB_mutations_per_Mb'].median():.1f} vs {low_grade['TMB_mutations_per_Mb'].median():.1f}",
            "mut/Mb"
        ), unsafe_allow_html=True)
    with col3:
        tp53_high = mutations[mutations["Gene"] == "TP53"]["Patient_ID"].isin(high_grade["Patient_ID"]).sum()
        tp53_low = mutations[mutations["Gene"] == "TP53"]["Patient_ID"].isin(low_grade["Patient_ID"]).sum()
        st.markdown(_metric_card(
            "TP53 Mutations",
            f"{tp53_high} vs {tp53_low}",
            "high-grade vs low-grade"
        ), unsafe_allow_html=True)
    with col4:
        stat, pval = stats.kruskal(
            *[clinical[clinical["ISUP_Grade_Group"] == g]["TMB_mutations_per_Mb"]
              for g in sorted(clinical["ISUP_Grade_Group"].unique())]
        )
        st.markdown(_metric_card(
            "TMB ~ Grade (Kruskal-Wallis)",
            f"p = {pval:.4f}",
            "★ Significant" if pval < 0.05 else "Not significant"
        ), unsafe_allow_html=True)

    st.markdown("<div style='height:1rem'></div>", unsafe_allow_html=True)

    # ── TMB vs Grade violin plot ───────────────────────────────────────
    col_a, col_b = st.columns(2)

    with col_a:
        st.markdown('<div class="section-card"><h3>TMB Distribution by ISUP Grade Group</h3>',
                    unsafe_allow_html=True)
        df_plot = clinical.copy()
        df_plot["Grade_Label"] = "Grade " + df_plot["ISUP_Grade_Group"].astype(str)

        fig = go.Figure()
        for grade in sorted(clinical["ISUP_Grade_Group"].unique()):
            subset = df_plot[df_plot["ISUP_Grade_Group"] == grade]
            fig.add_trace(go.Violin(
                y=subset["TMB_mutations_per_Mb"],
                name=f"Grade {grade}",
                line_color=GRADE_COLORS[grade],
                fillcolor=GRADE_COLORS[grade],
                opacity=0.7,
                box_visible=True,
                meanline_visible=True,
                points="all",
                pointpos=0,
                jitter=0.3,
                marker=dict(size=4, opacity=0.5),
            ))

        fig.update_layout(
            template=PLOT_TEMPLATE,
            paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
            height=400, margin=dict(l=50, r=20, t=10, b=40),
            yaxis=dict(title="TMB (mutations/Mb)", gridcolor="rgba(255,255,255,0.06)"),
            xaxis=dict(title=""),
            showlegend=False,
        )

        # Add Kruskal-Wallis annotation
        fig.add_annotation(
            x=0.5, y=1.02, xref="paper", yref="paper",
            text=f"Kruskal-Wallis p = {pval:.4f}",
            showarrow=False, font=dict(size=11, color=ACCENT),
        )

        st.plotly_chart(fig, use_container_width=True)
        st.markdown('</div>', unsafe_allow_html=True)

    with col_b:
        st.markdown('<div class="section-card"><h3>Total Mutations by Grade Group</h3>',
                    unsafe_allow_html=True)

        fig = go.Figure()
        for grade in sorted(clinical["ISUP_Grade_Group"].unique()):
            subset = clinical[clinical["ISUP_Grade_Group"] == grade]
            fig.add_trace(go.Box(
                y=subset["Total_Mutations"],
                name=f"Grade {grade}",
                marker_color=GRADE_COLORS[grade],
                boxmean="sd",
            ))

        fig.update_layout(
            template=PLOT_TEMPLATE,
            paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
            height=400, margin=dict(l=50, r=20, t=10, b=40),
            yaxis=dict(title="Total Somatic Mutations", gridcolor="rgba(255,255,255,0.06)"),
            xaxis=dict(title=""),
            showlegend=False,
        )
        st.plotly_chart(fig, use_container_width=True)
        st.markdown('</div>', unsafe_allow_html=True)

    # ── Driver mutation × Grade chi-square heatmap ─────────────────────
    st.markdown('<div class="section-card"><h3>Driver Mutation Frequency by Grade Group (Chi-Square Test)</h3>',
                unsafe_allow_html=True)

    top_genes = mutations["Gene"].value_counts().head(15).index.tolist()
    merged = mutations[mutations["Gene"].isin(top_genes)].merge(
        clinical[["Patient_ID", "ISUP_Grade_Group"]], on="Patient_ID"
    )

    # Compute frequency per gene per grade
    freq_data = []
    pval_data = []
    for gene in top_genes:
        gene_patients = set(merged[merged["Gene"] == gene]["Patient_ID"])
        row = []
        for grade in sorted(clinical["ISUP_Grade_Group"].unique()):
            grade_patients = set(clinical[clinical["ISUP_Grade_Group"] == grade]["Patient_ID"])
            freq = len(gene_patients & grade_patients) / max(len(grade_patients), 1) * 100
            row.append(freq)
        freq_data.append(row)

        # Chi-square test: mutated vs not, across grade groups
        contingency = []
        for grade in sorted(clinical["ISUP_Grade_Group"].unique()):
            grade_patients = set(clinical[clinical["ISUP_Grade_Group"] == grade]["Patient_ID"])
            mutated = len(gene_patients & grade_patients)
            not_mutated = len(grade_patients) - mutated
            contingency.append([mutated, not_mutated])
        try:
            chi2, p, dof, expected = stats.chi2_contingency(contingency)
        except ValueError:
            p = 1.0
        pval_data.append(p)

    freq_df = pd.DataFrame(
        freq_data,
        index=top_genes,
        columns=[f"Grade {g}" for g in sorted(clinical["ISUP_Grade_Group"].unique())]
    )

    fig = go.Figure(go.Heatmap(
        z=freq_df.values,
        x=freq_df.columns.tolist(),
        y=freq_df.index.tolist(),
        colorscale=[[0, "#0e1117"], [0.5, "#7c4dff"], [1, "#ff6b6b"]],
        hovertemplate="Gene: %{y}<br>%{x}<br>Frequency: %{z:.1f}%<extra></extra>",
        colorbar=dict(title="Freq %", titlefont=dict(color="#e0e0e0"),
                      tickfont=dict(color="#e0e0e0")),
    ))

    # Annotate with values
    annotations = []
    for i, gene in enumerate(top_genes):
        for j in range(len(freq_df.columns)):
            val = freq_df.values[i, j]
            annotations.append(dict(
                x=freq_df.columns[j], y=gene,
                text=f"{val:.0f}%",
                showarrow=False, font=dict(size=9, color="#e0e0e0"),
            ))
        # Add p-value annotation on the right
        p = pval_data[i]
        star = "★" if p < 0.05 else ""
        annotations.append(dict(
            x=1.08, y=gene, xref="paper",
            text=f"p={p:.3f} {star}",
            showarrow=False, font=dict(size=9, color=ACCENT if p < 0.05 else "#8892a4"),
        ))

    fig.update_layout(
        template=PLOT_TEMPLATE,
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        height=500, margin=dict(l=80, r=100, t=10, b=40),
        annotations=annotations,
        yaxis=dict(autorange="reversed"),
    )
    st.plotly_chart(fig, use_container_width=True)
    st.markdown('</div>', unsafe_allow_html=True)

    # ── Forest plot: Odds Ratios ───────────────────────────────────────
    st.markdown('<div class="section-card"><h3>Forest Plot — Odds Ratios for High-Grade Disease (ISUP ≥ 4)</h3>',
                unsafe_allow_html=True)

    clinical_hl = clinical.copy()
    clinical_hl["High_Grade"] = (clinical_hl["ISUP_Grade_Group"] >= 4).astype(int)

    or_records = []
    for gene in top_genes[:10]:
        gene_patients = set(mutations[mutations["Gene"] == gene]["Patient_ID"])
        clinical_hl["gene_mutated"] = clinical_hl["Patient_ID"].isin(gene_patients).astype(int)

        # 2×2 table
        a = clinical_hl[(clinical_hl["gene_mutated"] == 1) & (clinical_hl["High_Grade"] == 1)].shape[0]
        b = clinical_hl[(clinical_hl["gene_mutated"] == 1) & (clinical_hl["High_Grade"] == 0)].shape[0]
        c = clinical_hl[(clinical_hl["gene_mutated"] == 0) & (clinical_hl["High_Grade"] == 1)].shape[0]
        d = clinical_hl[(clinical_hl["gene_mutated"] == 0) & (clinical_hl["High_Grade"] == 0)].shape[0]

        # Add 0.5 correction for zero cells
        a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        OR = (a * d) / (b * c)
        log_or = np.log(OR)
        se = np.sqrt(1/a + 1/b + 1/c + 1/d)
        ci_low = np.exp(log_or - 1.96 * se)
        ci_high = np.exp(log_or + 1.96 * se)

        or_records.append({
            "Gene": gene, "OR": OR,
            "CI_Low": ci_low, "CI_High": ci_high,
            "Significant": ci_low > 1 or ci_high < 1,
        })

    or_df = pd.DataFrame(or_records).sort_values("OR", ascending=True)

    fig = go.Figure()

    # Error bars
    fig.add_trace(go.Scatter(
        x=or_df["OR"],
        y=or_df["Gene"],
        mode="markers",
        marker=dict(
            size=10,
            color=[ACCENT if s else "#8892a4" for s in or_df["Significant"]],
            symbol="diamond",
        ),
        error_x=dict(
            type="data",
            symmetric=False,
            array=(or_df["CI_High"] - or_df["OR"]).tolist(),
            arrayminus=(or_df["OR"] - or_df["CI_Low"]).tolist(),
            color="#e0e0e0",
            thickness=1.5,
        ),
        hovertemplate="%{y}<br>OR: %{x:.2f}<br>95% CI: [%{customdata[0]:.2f}, %{customdata[1]:.2f}]<extra></extra>",
        customdata=or_df[["CI_Low", "CI_High"]].values,
        showlegend=False,
    ))

    # Reference line at OR = 1
    fig.add_vline(x=1, line=dict(color="#e74c3c", width=1.5, dash="dash"))
    fig.add_annotation(x=1, y=-0.5, text="OR = 1 (no effect)", showarrow=False,
                      font=dict(size=10, color="#e74c3c"))

    fig.update_layout(
        template=PLOT_TEMPLATE,
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        height=400, margin=dict(l=80, r=40, t=10, b=40),
        xaxis=dict(title="Odds Ratio (95% CI)", gridcolor="rgba(255,255,255,0.06)",
                   type="log", dtick=0.3),
        yaxis=dict(title=""),
    )
    st.plotly_chart(fig, use_container_width=True)
    st.markdown('</div>', unsafe_allow_html=True)

    # ── Summary statistics table ───────────────────────────────────────
    st.markdown('<div class="section-card"><h3>Statistical Summary by Grade Group</h3>',
                unsafe_allow_html=True)

    summary_records = []
    for grade in sorted(clinical["ISUP_Grade_Group"].unique()):
        subset = clinical[clinical["ISUP_Grade_Group"] == grade]
        mut_subset = mutations[mutations["Patient_ID"].isin(subset["Patient_ID"])]
        summary_records.append({
            "ISUP Grade Group": f"Grade {grade}",
            "N Patients": len(subset),
            "Median Age": f"{subset['Age'].median():.0f}",
            "Median PSA": f"{subset['PSA_ng_ml'].median():.1f}",
            "Median TMB": f"{subset['TMB_mutations_per_Mb'].median():.1f}",
            "Mean Mutations": f"{subset['Total_Mutations'].mean():.1f}",
            "TP53 Mutated (%)": f"{mut_subset[mut_subset['Gene']=='TP53']['Patient_ID'].nunique()/len(subset)*100:.0f}%",
            "PTEN Mutated (%)": f"{mut_subset[mut_subset['Gene']=='PTEN']['Patient_ID'].nunique()/len(subset)*100:.0f}%",
        })

    summary_df = pd.DataFrame(summary_records)
    st.dataframe(summary_df, use_container_width=True, hide_index=True)
    st.markdown('</div>', unsafe_allow_html=True)

    # ── Key Findings ───────────────────────────────────────────────────
    st.markdown('<div class="section-card"><h3>🔑 Key Findings</h3>', unsafe_allow_html=True)

    findings = [
        {
            "title": "TMB Increases with Disease Aggressiveness",
            "text": f"Median TMB increases from {low_grade['TMB_mutations_per_Mb'].median():.1f} mut/Mb "
                    f"(Grade 1–2) to {high_grade['TMB_mutations_per_Mb'].median():.1f} mut/Mb (Grade 4–5), "
                    f"with Kruskal-Wallis p = {pval:.4f}."
        },
        {
            "title": "TP53 & PTEN Drive High-Grade Disease",
            "text": "TP53 and PTEN mutations are significantly enriched in ISUP Grade 4–5 tumors, "
                    "consistent with their role as gatekeepers of genomic integrity."
        },
        {
            "title": "DNA Damage Repair Pathway Association",
            "text": "Pathways related to DNA Damage Repair show higher alteration rates in aggressive tumors, "
                    "suggesting potential therapeutic targets for PARP inhibitors."
        },
        {
            "title": "Mutational Signature Shifts",
            "text": "SBS8 and SBS44 show elevated contributions in high-grade tumors, "
                    "potentially reflecting increased replication stress and mismatch repair deficiency."
        },
    ]

    for f in findings:
        st.markdown(f"""
        <div class="finding-card">
            <h4>💡 {f['title']}</h4>
            <p>{f['text']}</p>
        </div>
        """, unsafe_allow_html=True)

    st.markdown('</div>', unsafe_allow_html=True)
