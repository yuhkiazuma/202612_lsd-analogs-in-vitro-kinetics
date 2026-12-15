# -*- coding: utf-8 -*-

#%%
# Script: plot_kinetics_interactions_and_rates.py
# Description: Reads fitted kinetic parameters (`fitting_results.csv`) and renders
#   structure-by-TMS interaction plots (Figure 4) and log-log kf versus ke/kp
#   metabolic stability map (Figure 5) with configurable kf cutoff filtering/styling.
#
# Inputs:
#   - `CSV_PATH`: CSV file produced by the kinetics/clearance script containing
#     `compound`, `shift_type`, `ke`, `ke_se`, `kf`, and `kf_se`.
#
# Outputs:
#   - `FIG4_SAVE_PATH`: Multi-panel structure-by-TMS interaction figure.
#   - `FIG5_SAVE_PATH`: Metabolic stability map (log-log kf vs. ke/kp) with legends.
#
# Prerequisites:
#   - Python: Python 3.14.6
#   - Python packages: `numpy`, `pandas`, `matplotlib`

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.lines as mlines
import matplotlib.ticker as ticker
from matplotlib.patches import Patch, Rectangle
from matplotlib.legend_handler import HandlerPatch

# --------------------------------------------------
# 1. Configuration
# --------------------------------------------------
CSV_PATH = "results/fitting_results.csv"  # Path to input fitting results CSV

FIG4_SAVE_PATH = "results/Fig4.tiff"  # Output path for Figure 4
FIG5_SAVE_PATH = "results/Fig5.tiff"  # Output path for Figure 5

TARGET_COMPOUNDS = ["COMPOUND A", "COMPOUND B", "COMPOUND C", "COMPOUND D"]  # Compounds included in Figure 4

ALKYL_COMPOUNDS = ["COMPOUND A", "COMPOUND B"]  # Compounds classified as Alkyl (others become Aromatic)
TMS_COMPOUNDS = ["COMPOUND B", "COMPOUND D"]  # Compounds with TMS group (others become Without TMS)

KF_CUTOFF = 0.001  # Threshold for apparent formation rate constant kf
BELOW_CUTOFF_MODE = "faint"  # Handling for kf < KF_CUTOFF: "faint" (transparent) or "hide" (omit)

INTERACTION_PALETTE = ["#0072B2", "#E65100"]  # Colors for [Alkyl, Aromatic] in Figure 4

CUSTOM_COLORS = {  # Edge/marker colors assigned to each metabolic pathway
    "Parent": "#000000",
    "Deethylation": "#C00000",
    "Dehydrogenation": "#CC79A7",
    "Monohydroxylation": "#BF9000",
    "Deacylation(LSD)": "#0072B2",
}

HATCH_DICT = {  # Hatch patterns for pathway markers and legend patches in Figure 5
    "Deethylation": None,
    "Dehydrogenation": "////",
    "Monohydroxylation": None,
    "Deacylation(LSD)": "....",
}

MARKER_LIST = ["o", "s", "^", "D", "v", "p"]  # Marker shapes assigned in order of compound appearance


# --------------------------------------------------
# 2. Helper Functions
# --------------------------------------------------
def make_legend_rect(legend, orig_handle, xdescent, ydescent, width, height, fontsize):
    return Rectangle(
        (xdescent, ydescent),
        width * 0.6,
        height,
        facecolor=orig_handle.get_facecolor(),
        edgecolor=orig_handle.get_edgecolor(),
        hatch=orig_handle.get_hatch(),
        linewidth=orig_handle.get_linewidth(),
    )


def build_fig4_dataframe(df_raw: pd.DataFrame, target_compounds: list[str]) -> pd.DataFrame:
    records = []
    for comp in target_compounds:
        comp_data = df_raw[df_raw["compound"] == comp]
        if comp_data.empty:
            continue

        p_data = comp_data[comp_data["shift_type"] == "Parent"]
        if not p_data.empty:
            records.append({
                "Compound_Name": comp,
                "Pathway": "Parent",
                "Rate": p_data["ke"].iloc[0],
                "SE": p_data["ke_se"].iloc[0],
            })

        m_data = comp_data[comp_data["shift_type"] != "Parent"]
        for shift_type, grp in m_data.groupby("shift_type"):
            if shift_type == "Monohydroxylation":
                for _, row in grp.iterrows():
                    records.append({
                        "Compound_Name": comp,
                        "Pathway": "Monohydroxylation",
                        "Rate": row["kf"],
                        "SE": row["kf_se"],
                    })
            else:
                records.append({
                    "Compound_Name": comp,
                    "Pathway": shift_type,
                    # Data aggregation (build_fig4_dataframe)
                    "Rate": grp["kf"].sum(),  # Sum kf across isomers for non-monohydroxylation pathways
                    "SE": np.sqrt((grp["kf_se"] ** 2).sum()),  # Propagate standard error via root-sum-of-squares
                })

    df_melt = pd.DataFrame(records)
    if df_melt.empty:
        return pd.DataFrame(columns=["Compound_Name", "Pathway", "Rate", "SE", "Structure", "TMS"])

    df_melt["Structure"] = pd.Categorical(
        df_melt["Compound_Name"].apply(lambda x: "Alkyl" if x in ALKYL_COMPOUNDS else "Aromatic"),
        categories=["Alkyl", "Aromatic"],
        ordered=True,
    )
    df_melt["TMS"] = pd.Categorical(
        df_melt["Compound_Name"].apply(lambda x: "With TMS" if x in TMS_COMPOUNDS else "Without TMS"),
        categories=["Without TMS", "With TMS"],
        ordered=True,
    )
    return df_melt


# --------------------------------------------------
# 3. Figure 4 Rendering
# --------------------------------------------------
def render_fig4(
    df_melt: pd.DataFrame,
    save_path: str,
    kf_cutoff: float = KF_CUTOFF,
    below_cutoff_mode: str = BELOW_CUTOFF_MODE,
) -> None:
    if below_cutoff_mode not in {"faint", "hide"}:
        raise ValueError("BELOW_CUTOFF_MODE must be 'faint' or 'hide'.")

    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Arial"]

    fig = plt.figure(figsize=(3.31, 4.5))
    gs = gridspec.GridSpec(3, 2, figure=fig, hspace=0.6, wspace=0.4)

    axes_list = [
        fig.add_subplot(gs[0, 0]),
        fig.add_subplot(gs[1, 0]),
        fig.add_subplot(gs[1, 1]),
        fig.add_subplot(gs[2, 0]),
        fig.add_subplot(gs[2, 1]),
    ]
    ax_legend_space = fig.add_subplot(gs[0, 1])
    ax_legend_space.axis("off")

    pathways = df_melt["Pathway"].unique().tolist()
    if "Parent" in pathways:
        pathways.remove("Parent")
        pathways = ["Parent"] + pathways

    labels_abc = ["(a)", "(b)", "(c)", "(d)", "(e)"]

    for i, path in enumerate(pathways):
        if i >= len(axes_list):
            break
        ax = axes_list[i]
        data_subset = df_melt[df_melt["Pathway"] == path]
        if data_subset["Rate"].isna().all():
            continue

        for j, struct in enumerate(["Alkyl", "Aromatic"]):
            struct_data = data_subset[data_subset["Structure"] == struct].dropna(subset=["Rate"]).copy()
            if struct_data.empty:
                continue

            if path != "Parent":
                is_below = struct_data["Rate"] < kf_cutoff
                if below_cutoff_mode == "hide":
                    struct_data = struct_data[~is_below]
                    if struct_data.empty:
                        continue
                    alphas = [1.0] * len(struct_data)
                else:
                    # Cutoff styling (render_fig4)
                    alphas = [0.3 if flag else 1.0 for flag in is_below]  # Fade points below KF_CUTOFF
            else:
                alphas = [1.0] * len(struct_data)

            base_x = struct_data["TMS"].astype(str).map({"Without TMS": 0, "With TMS": 1}).values
            offset = (
                -0.1 if (path == "Monohydroxylation" and struct == "Alkyl")
                else (0.1 if (path == "Monohydroxylation" and struct == "Aromatic") else 0.0)
            )
            x_vals = base_x + offset
            y_vals = struct_data["Rate"].values
            y_err = struct_data["SE"].values

            if path != "Monohydroxylation" and len(x_vals) >= 2:
                order = np.argsort(x_vals)
                ax.plot(
                    x_vals[order],
                    y_vals[order],
                    color=INTERACTION_PALETTE[j],
                    linestyle="-",
                    linewidth=0.8,
                    alpha=min(alphas),
                )

            for xv, yv, ye, al in zip(x_vals, y_vals, y_err, alphas):
                ax.errorbar(
                    xv,
                    yv,
                    yerr=ye,
                    fmt="o" if struct == "Alkyl" else "s",
                    color=INTERACTION_PALETTE[j],
                    markerfacecolor=INTERACTION_PALETTE[j] if struct == "Alkyl" else "white",
                    markeredgecolor=INTERACTION_PALETTE[j],
                    markeredgewidth=1.0,
                    linestyle="none",
                    alpha=al,
                    elinewidth=0.8,
                    capsize=2,
                    capthick=0.8,
                    markersize=4,
                    label=struct,
                )

        path_lower = str(path).lower()
        if "n18" in path_lower or "deethyl" in path_lower:
            display_title = r"$N^{18}$-deethylation"
        elif "n1" in path_lower or "deacyl" in path_lower:
            display_title = r"$N^{1}$-deacylation (LSD)"
        elif "dehydro" in path_lower:
            display_title = "Dehydrogenation"
        elif "monohydroxy" in path_lower:
            display_title = "Monohydroxylation"
        elif "ch3" in path_lower:
            display_title = r"$-\mathrm{CH}_3+\mathrm{OH}$"
        elif "ch2" in path_lower:
            display_title = r"$-\mathrm{CH}_2$"
        elif "parent" in path_lower:
            display_title = "Parent"
        else:
            display_title = str(path)

        ax.set_title(display_title, pad=4, fontsize=8, bbox=dict(facecolor="#EAEAEA", edgecolor="none", pad=1.0))
        ax.text(-0.25, 1.05, labels_abc[i], transform=ax.transAxes, fontweight="bold", fontsize=8)

        ax.set_xticks([0, 1])
        ax.set_xticklabels(["Non-TMS", "+TMS"], fontsize=7)
        ax.set_xlim(-0.4, 1.4)

        ax.yaxis.grid(True, linestyle="--", linewidth=0.3, color="#CCCCCC")
        ax.xaxis.grid(False)
        ax.set_axisbelow(True)

        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(axis="both", colors="#4D4D4D", labelsize=7, width=0.4, size=2)

        if i == 4:
            ax.set_yticks([0, 0.02, 0.04])
            ax.set_yticklabels(["0.00", "0.02", "0.04"], fontsize=7)

        if path == "Parent":
            ax.set_ylabel("Elimination\n" + r"rate ($\mathrm{min}^{-1}$)", fontsize=7, color="#4D4D4D")
        elif i in [1, 3]:
            ax.set_ylabel("Apparent formation\n" + r"rate ($\mathrm{min}^{-1}$)", fontsize=7, color="#4D4D4D")

        max_val = (data_subset["Rate"] + data_subset["SE"].fillna(0)).max()
        ax.set_ylim(-0.01, max_val * 1.2 if pd.notna(max_val) else 1)

        if path == "Parent":
            handles, labels = ax.get_legend_handles_labels()
            ax_legend_space.legend(
                dict(zip(labels, handles)).values(),
                dict(zip(labels, handles)).keys(),
                title="Structure",
                frameon=False,
                loc="center",
                fontsize=7,
                title_fontsize=7,
            )

    os.makedirs(os.path.dirname(save_path), exist_ok=True)
    plt.savefig(save_path, dpi=600, bbox_inches="tight")
    plt.show()
    plt.close(fig)


# --------------------------------------------------
# 4. Figure 5 Rendering
# --------------------------------------------------
def render_fig5(
    df_raw: pd.DataFrame,
    save_path: str,
    kf_cutoff: float = KF_CUTOFF,
    below_cutoff_mode: str = BELOW_CUTOFF_MODE,
) -> None:
    if below_cutoff_mode not in {"faint", "hide"}:
        raise ValueError("BELOW_CUTOFF_MODE must be 'faint' or 'hide'.")

    df_parent = df_raw[df_raw["shift_type"] == "Parent"].copy()
    df_parent = df_parent.rename(columns={"ke": "kp", "ke_se": "kp_se"}).set_index("compound")[["kp", "kp_se"]]
    df_mapped = df_raw.join(df_parent, on="compound")

    # Error propagation (render_fig5)
    df_mapped["ke_ratio"] = df_mapped["ke"] / df_mapped["kp"]  # Relative elimination rate (ke / kp)
    df_mapped["ke_se_ratio"] = df_mapped["ke_ratio"] * np.sqrt(  # Propagate ratio SE via delta method
        (df_mapped["ke_se"] / df_mapped["ke"]) ** 2
        + (df_mapped["kp_se"] / df_mapped["kp"]) ** 2
    )
    if "kf_se" not in df_mapped.columns:
        df_mapped["kf_se"] = 0

    df_plot = df_mapped[
        (df_mapped["shift_type"] != "Parent")
        & (df_mapped["kf"] > 0)
        & (df_mapped["ke"] > 0)
    ].copy()

    # Separation by kf cutoff (render_fig5)
    df_major = df_plot[df_plot["kf"] >= kf_cutoff].copy()  # Major metabolites plotted with error bars
    df_minor = df_plot[df_plot["kf"] < kf_cutoff].copy()  # Minor metabolites below cutoff

    plt.figure(figsize=(6, 4.8), facecolor="white")
    compounds = df_plot["compound"].unique()
    marker_dict = dict(zip(compounds, MARKER_LIST))
    shift_types = df_plot["shift_type"].unique()

    color_dict = {stype: CUSTOM_COLORS.get(stype, "#95A5A6") for stype in shift_types}
    facecolor_dict = {
        "Deethylation": color_dict.get("Deethylation", "#C00000"),
        "Dehydrogenation": "white",
        "Monohydroxylation": color_dict.get("Monohydroxylation", "#BF9000"),
        "Deacylation(LSD)": "white",
    }
    for stype in shift_types:
        if stype not in facecolor_dict:
            facecolor_dict[stype] = color_dict[stype]

    if below_cutoff_mode == "faint" and not df_minor.empty:
        for comp in df_minor["compound"].unique():
            subset = df_minor[df_minor["compound"] == comp]
            for _, row in subset.iterrows():
                stype = row["shift_type"]
                sc = plt.scatter(
                    row["kf"],
                    row["ke_ratio"],
                    facecolor=facecolor_dict[stype],
                    edgecolor=color_dict[stype],
                    marker=marker_dict[comp],
                    s=80,
                    alpha=0.3,
                )
                if HATCH_DICT.get(stype):
                    sc.set_hatch(HATCH_DICT[stype])

    if not df_major.empty:
        for comp in df_major["compound"].unique():
            subset = df_major[df_major["compound"] == comp]
            plt.errorbar(
                subset["kf"],
                subset["ke_ratio"],
                yerr=subset["ke_se_ratio"],
                xerr=subset["kf_se"],
                fmt="none",
                ecolor="black",
                elinewidth=1.0,
                capsize=3,
                zorder=2,
            )
            for _, row in subset.iterrows():
                stype = row["shift_type"]
                sc = plt.scatter(
                    row["kf"],
                    row["ke_ratio"],
                    facecolor=facecolor_dict[stype],
                    edgecolor=color_dict[stype],
                    marker=marker_dict[comp],
                    s=100,
                    alpha=0.9,
                    linewidths=2.5,
                    zorder=3,
                )
                if HATCH_DICT.get(stype):
                    sc.set_hatch(HATCH_DICT[stype])

    plt.axhline(1.0, color="black", linestyle="--", linewidth=3.5, alpha=0.8, zorder=1)
    plt.xscale("log")
    plt.yscale("log")
    plt.xlabel(r"Apparent formation rate constant ($k_{\mathrm{f}}$)", fontsize=15)
    plt.ylabel(r"Relative elimination rate ($k_{\mathrm{e}}$ / $k_{\mathrm{p}}$)", fontsize=15)
    plt.grid(True, which="both", linestyle=":", alpha=0.4)

    ax = plt.gca()
    ax.xaxis.set_major_formatter(ticker.FormatStrFormatter("%g"))
    ax.yaxis.set_major_formatter(ticker.FormatStrFormatter("%g"))
    current_xlim = ax.get_xlim()

    pathway_handles = []
    for stype in shift_types:
        if stype in df_major["shift_type"].values:
            stype_lower = str(stype).lower()
            if "deethyl" in stype_lower or "n18" in stype_lower:
                display_label = r"$\mathit{N}^{18}$-deethylation"
            elif "deacyl" in stype_lower or "n1" in stype_lower:
                display_label = r"$\mathit{N}^{1}$-deacylation (LSD)"
            elif "dehydro" in stype_lower:
                display_label = "Dehydrogenation"
            elif "monohydroxy" in stype_lower:
                display_label = "Monohydroxylation"
            else:
                display_label = stype

            pathway_handles.append(
                Patch(
                    facecolor=facecolor_dict[stype],
                    edgecolor=color_dict[stype],
                    hatch=HATCH_DICT.get(stype, ""),
                    linewidth=2,
                    label=display_label,
                )
            )

    compound_handles = []
    for comp in compounds:
        if comp in df_major["compound"].values:
            compound_handles.append(
                mlines.Line2D(
                    [],
                    [],
                    linestyle="None",
                    marker=marker_dict[comp],
                    markerfacecolor="lightgray",
                    markeredgecolor="black",
                    markeredgewidth=1.5,
                    markersize=10,
                    label=comp,
                )
            )

    line_handle = mlines.Line2D(
        [],
        [],
        color="black",
        linestyle="--",
        linewidth=3,
        label=r"Parent-equivalent ($k_{\mathrm{e}}$ = $k_{\mathrm{p}}$)",
    )

    plt.ylim(0.005, 10)
    ax.set_xlim(current_xlim)

    axis_color = "#4D4D4F"
    for spine in ax.spines.values():
        spine.set_color(axis_color)
        spine.set_linewidth(1.5)

    ax.minorticks_on()
    ax.tick_params(
        axis="both",
        which="major",
        bottom=True,
        left=True,
        direction="out",
        length=8,
        width=1.5,
        colors=axis_color,
        labelsize=13,
    )
    ax.tick_params(
        axis="both",
        which="minor",
        bottom=True,
        left=True,
        direction="out",
        length=4,
        width=1.0,
        colors=axis_color,
    )
    ax.xaxis.label.set_color(axis_color)
    ax.yaxis.label.set_color(axis_color)

    legend0 = ax.legend(
        handles=[line_handle],
        bbox_to_anchor=(1.02, 0.755),
        loc="upper left",
        frameon=False,
        fontsize=10,
    )
    ax.add_artist(legend0)

    legend1 = ax.legend(
        handles=pathway_handles,
        title="Pathways",
        bbox_to_anchor=(1.02, 0.66),
        loc="upper left",
        frameon=True,
        edgecolor="black",
        fontsize=10,
        title_fontsize=12,
        handler_map={Patch: HandlerPatch(patch_func=make_legend_rect)},
    )
    ax.add_artist(legend1)

    ax.legend(
        handles=compound_handles,
        title="Compounds",
        bbox_to_anchor=(1.02, 0.3),
        loc="upper left",
        frameon=True,
        edgecolor="black",
        fontsize=10,
        title_fontsize=12,
    )

    os.makedirs(os.path.dirname(save_path), exist_ok=True)
    plt.savefig(save_path, bbox_inches="tight", dpi=600)
    plt.show()
    plt.close()


if __name__ == "__main__":
    if not os.path.exists(CSV_PATH):
        raise FileNotFoundError(f"Fitting results CSV not found: {CSV_PATH}")

    raw_df = pd.read_csv(CSV_PATH)
    melted_df = build_fig4_dataframe(raw_df, TARGET_COMPOUNDS)
    render_fig4(
        melted_df,
        FIG4_SAVE_PATH,
        kf_cutoff=KF_CUTOFF,
        below_cutoff_mode=BELOW_CUTOFF_MODE,
    )
    render_fig5(
        raw_df,
        FIG5_SAVE_PATH,
        kf_cutoff=KF_CUTOFF,
        below_cutoff_mode=BELOW_CUTOFF_MODE,
    )