# -*- coding: utf-8 -*-

#%%
# Script: extract_peaks_and_plot_time_course.py
# Description: Extracts chromatographic peak tables from Agilent MassHunter `.xls`
#   reports, clusters retention times to assign feature labels, exports processed CSVs
#   for downstream kinetic modeling, and renders the multi-panel Figure 2 time-course.
#
# Inputs:
#   - `FILEPATHS`: Glob pattern(s) matching Agilent MassHunter analytical `.xls`
#     files (e.g., `data/*.xls`), where row 0 col 12 encodes
#     `HLM<time>`, `min<replicate>`, and `<YYMMDD>` date (e.g., `LSD_HLM5min1-1uL-251113`).
#   - `TARGET_MZ_LIST`: Ordered list of target precursor/product `m/z` values
#     assigned sequentially across delimiter blocks (`フラグメンタ電圧`).
#
# Outputs:
#   - Processed peak CSV: `CSV_SAVE_PATH` (`{CSV_OUTPUT_DIR}/{COMPOUND_NAME}_processed.csv`)
#     with columns `label`, `mz`, `RT`, `time`, `Area`, `n`, `date` for use in
#     `n1_acyl_lsd_kinetics_clearance.py`.
#   - Multi-panel time-course figure: `SAVE_PATH` (TIFF, 600 dpi).
#
# Prerequisites:
#   - Python: Python 3.14.6
#   - Python packages: `numpy`, `pandas`, `matplotlib`, `scipy`, `xlrd`
#   - File naming & configuration:
#     - Source `.xls` sample name (cell `[0, 12]`) follows `<prefix>_HLM<time>min<n>-...-<YYMMDD>`.
#     - Configure `FILEPATHS`, `TARGET_MZ_LIST`, `PARENT_MZ`, `PARENT_RT`,
#       `AREA_THRESHOLD`, `RT_MAX`, `DEFAULT_RT_THRESHOLD`, `RT_THRESHOLDS_BY_MZ`,
#       `EXCLUDE_CONFIG`, `CUSTOM_LABELS`, `COMPOUND_NAME`, `CSV_OUTPUT_DIR`, and `SAVE_PATH`.

import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from scipy.cluster.hierarchy import linkage, fcluster
import glob

# --------------------------------------------------
# 1. Data Extraction and Preprocessing
# --------------------------------------------------
# Example (dummy) target m/z values
TARGET_MZ_LIST = [324.2070, 350.2000, 400.3000]

FILEPATHS = [
    "data/*.xls",
]


PARENT_MZ = 400.3000
PARENT_RT = 14.9

AREA_THRESHOLD = 100000
RT_MAX = 17.0

# Default retention time tolerance (min) for grouping peaks into the same feature via hierarchical clustering
DEFAULT_RT_THRESHOLD = 0.3

# Per-m/z retention time tolerance overrides (min) for distinguishing closely eluting peaks at a specific m/z
RT_THRESHOLDS_BY_MZ = {
    350.2000: 0.1,
}

# Label filtering and renumbering configuration for Fig. 2
# Metabolite numbering used in Fig. 2 (assigned automatically in Section 1):
#   SBxx  = metabolites that retain the acyl group
#   NSBxx = metabolites without the acyl group (e.g., LSD itself)
#   xx    = two-digit serial number
# Numbers are given in ascending order of m/z and then retention time, NSBxx first, then SBxx.
# CUSTOM_LABELS and EXCLUDE_CONFIG below refer to these numbered labels.
EXCLUDE_CONFIG = {
    "SB06": True,# Exclude targets not to be analyzed, such as isotopes
}

CUSTOM_LABELS = {
    "NSB02": "NSB02\n(LSD)",
}

SAVE_PATH = "results/Fig.2.tiff"

# Directory where processed CSV files are saved for use by the next analysis script (n1_acyl_lsd_kinetics_clearance.py)
CSV_OUTPUT_DIR = "data/processed_data"


COMPOUND_NAME = "COMPOUND A"
CSV_SAVE_PATH = os.path.join(CSV_OUTPUT_DIR, f"{COMPOUND_NAME}_processed.csv")

# Three-color palette that remains distinguishable in grayscale
CUSTOM_COLORS = ['#0072B2', '#E65100', '#880E4F']

def extract_peak_table(filepath: str, target_mz_list: list[float]) -> pd.DataFrame:
    """Extract peak area, retention time, and metadata from a single Agilent MassHunter Analytical report (.xls)."""
    
    cols = ["peakNo", "RTsta", "RT", "RTend", "Area", "mz", "time", "n", "date"]
    try:
        raw_df = pd.read_excel(filepath, engine="xlrd")
        table = raw_df.iloc[24:400, [0, 2, 4, 6, 12]].copy()
        table.columns = ["peakNo", "RTsta", "RT", "RTend", "Area"]
        table = table.dropna(thresh=1).reset_index(drop=True)

        assigned_mz = []
        mz_idx = 0
        delimiter = "フラグメンタ電圧" # Japanese-locale report; use "Fragmentor Voltage" for English-locale reports

        for cell in table.iloc[:, 0]:
            while mz_idx < len(target_mz_list):
                if isinstance(cell, (int, float)):
                    assigned_mz.append(target_mz_list[mz_idx])
                    break
                if cell == delimiter:
                    assigned_mz.append(np.nan)
                    mz_idx += 1
                    break
                assigned_mz.append(np.nan)
                break

        n_rows = len(assigned_mz)
        if n_rows == 0:
            return pd.DataFrame(columns=cols)

        extracted = table.iloc[:n_rows].copy()
        extracted["mz"] = assigned_mz
        extracted = extracted.dropna(how="any")
        if extracted.empty:
            return pd.DataFrame(columns=cols)

        source_name = str(raw_df.iloc[0, 12])
        time_match = re.search(r"HLM(\d+\.?\d*)", source_name)
        rep_match = re.search(r"min(\d+)", source_name)
        date_match = re.search(r"(\d{6})", source_name)

        extracted["time"] = float(time_match.group(1)) if time_match else np.nan
        extracted["n"] = int(rep_match.group(1)) if rep_match else np.nan
        extracted["date"] = (
            pd.to_datetime(date_match.group(1), format="%y%m%d")
            if date_match
            else pd.NaT
        )
        return extracted[cols].reset_index(drop=True)
    except Exception as exc:
        print(f"Error processing {filepath}: {exc}")
        return pd.DataFrame(columns=cols)


def cluster_retention_times(
    rt_values: np.ndarray,
    threshold: float = DEFAULT_RT_THRESHOLD,
    linkage_method: str = "complete",
) -> np.ndarray:
    """Group retention times by hierarchical clustering using complete linkage."""
    arr = np.asarray(rt_values)
    if arr.size == 0:
        return np.array([])
    z_matrix = linkage(arr.reshape(-1, 1), method=linkage_method)
    return fcluster(z_matrix, threshold, criterion="distance") - 1


def generate_label_map(df: pd.DataFrame, exclude_config: dict[str, bool]) -> dict[str, str]:
    """Build a display label mapping with optional index packing for excluded entries."""
    candidate_labels = [lbl for lbl in df["label"].unique() if lbl != "Parent"]
    grouped: dict[str, list[tuple[int, str]]] = {}

    for lbl in candidate_labels:
        match = re.match(r"([a-zA-Z]+)(\d+)", str(lbl))
        if match:
            prefix, num_str = match.groups()
            grouped.setdefault(prefix, []).append((int(num_str), lbl))

    label_map = {"Parent": "Parent"}
    for prefix, items in grouped.items():
        items.sort(key=lambda item: item[0])
        next_idx = 1

        for _, orig_label in items:
            if orig_label in exclude_config:
                if not exclude_config[orig_label]:
                    next_idx += 1
                continue
            label_map[orig_label] = f"{prefix}{next_idx:02d}"
            next_idx += 1

    return label_map


# --------------------------------------------------
# 2. Data Aggregation and Label Assignment
# --------------------------------------------------
expanded_paths: list[str] = []
for pattern in FILEPATHS:
    expanded_paths.extend(glob.glob(pattern))

frames = [extract_peak_table(fp, TARGET_MZ_LIST) for fp in expanded_paths]
frames = [f for f in frames if not f.empty]
df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()

if df.empty:
    raise ValueError("No valid peak data extracted from the specified files.")

df["RT"] = pd.to_numeric(df["RT"], errors="coerce").fillna(0)
df["Area"] = pd.to_numeric(df["Area"], errors="coerce").fillna(0)
df = df[(df["Area"] >= AREA_THRESHOLD) & (df["RT"] < RT_MAX)].copy()
df = df.sort_values(by=["mz", "RT"], ascending=[True, True]).reset_index(drop=True)

df["cluster"] = -1
for mz in df["mz"].unique():
    mz_mask = (df["mz"] == mz) & (df["RT"] > 0)
    for dt in df.loc[mz_mask, "date"].unique():
        sub_mask = mz_mask & (df["date"] == dt)
        rts = df.loc[sub_mask, "RT"]
        if len(rts) < 2:
            continue
        thresh = RT_THRESHOLDS_BY_MZ.get(mz, DEFAULT_RT_THRESHOLD)
        df.loc[sub_mask, "cluster"] = cluster_retention_times(rts.values, threshold=thresh)

df["RT_median"] = df.groupby(["mz", "cluster", "date"])["RT"].transform("median")
df["label"] = df.apply(
    lambda row: f"mz{row['mz']:.4f}_RT{row['RT_median']:.1f}min", axis=1
)

df_final = df[["label", "mz", "RT", "time", "Area", "n", "date"]].sort_values(
    ["date", "mz", "RT"]
).reset_index(drop=True)

# Retain labels with at least 5 replicates in at least 2 incubation time points
rep_counts = df_final.groupby(["label", "time"])["time"].transform("count")
valid_time_counts = df_final[rep_counts >= 5].groupby("label")["time"].nunique()
target_labels = valid_time_counts[valid_time_counts >= 2].index
df_final = df_final[df_final["label"].isin(target_labels)].reset_index(drop=True)

os.makedirs(CSV_OUTPUT_DIR, exist_ok=True)
df_final.to_csv(CSV_SAVE_PATH, index=False, encoding="utf-8-sig")
print(f"Saved processed data: {CSV_SAVE_PATH}")

df_plot = (
    df_final.groupby(["mz", "label", "time"])
    .agg(mean_area=("Area", "mean"), std_area=("Area", "std"))
    .reset_index()
)
df_plot["RT"] = df_plot["label"].str.extract(r"RT([\d\.]+)min").astype(float)

mz_labels_df = df_plot[["mz", "label", "RT"]].drop_duplicates().copy()
is_parent_meta = (mz_labels_df["mz"] == PARENT_MZ) & (mz_labels_df["RT"] == PARENT_RT)
mz_labels_df.loc[is_parent_meta, "label"] = "Parent"

is_parent_plot = (df_plot["mz"] == PARENT_MZ) & (df_plot["RT"] == PARENT_RT)
df_plot.loc[is_parent_plot, "label"] = "Parent"

# Label pool for non-parent features: NSB01-NSB03 (no acyl group), then SB01-SB18 (acyl group retained).
# Features are named in the order of ascending m/z, then retention time.
# Edit the ranges below to match the number of features detected in your study.
# remaining_names = [f"M{i:02d}" for i in range(1, 10)]
grouped_mz_labels = mz_labels_df.sort_values(by=["mz", "RT"]).reset_index(drop=True)
remaining_names = [f"NSB{i:02d}" for i in range(1, 4)] + [
    f"SB{i:02d}" for i in range(1, 19)
]


non_parent_labels = grouped_mz_labels.loc[
    grouped_mz_labels["label"] != "Parent", "label"
].unique()

base_label_map = dict(zip(non_parent_labels, remaining_names))
base_label_map["Parent"] = "Parent"

grouped_mz_labels["label"] = (
    grouped_mz_labels["label"].map(base_label_map).fillna(grouped_mz_labels["label"])
)
df_plot["label"] = df_plot["label"].map(base_label_map).fillna(df_plot["label"])

# --------------------------------------------------
# 3. Figure 2 Generation and Export
# --------------------------------------------------
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "font.size": 10,
    "axes.labelsize": 10,
    "axes.titlesize": 10,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 8,
    "lines.linewidth": 1.0,
    "axes.linewidth": 0.5,
    "axes.edgecolor": "black",
    "grid.linewidth": 0.3,
})

X_TICKS = [0, 60, 120]
X_LABELS = ["0", "60", "120"]
MARKERS = ["o", "x", "s", "D", "^", "v", "p", "d", "p", "*", "h", "H"]


def plot_mz_panel(
    ax: plt.Axes,
    mz: float,
    plot_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    label_map: dict[str, str],
) -> None:
    """Render time-course peak area curves for all features sharing a given m/z."""
    mz_meta = meta_df[meta_df["mz"] == mz]
    labels_in_mz = mz_meta["label"].unique()
    colors = [CUSTOM_COLORS[i % len(CUSTOM_COLORS)] for i in range(len(labels_in_mz))]

    for idx, lbl in enumerate(labels_in_mz):
        display_lbl = label_map.get(lbl, lbl)
        color = colors[idx]
        marker = MARKERS[idx % len(MARKERS)]
        series = plot_df[(plot_df["mz"] == mz) & (plot_df["label"] == lbl)]

        if marker in ["x", "+", "|", "_"]:
            mec, mfc = color, "none"
        else:
            mec, mfc = "none", color

        ax.errorbar(
            series["time"],
            series["mean_area"],
            yerr=series["std_area"],
            marker=marker,
            markersize=5,
            linestyle="-",
            linewidth=1.0,
            color=color,
            alpha=0.8,
            ecolor=color,
            elinewidth=0.6,
            capsize=3,
            capthick=0.6,
            label=display_lbl,
            markeredgecolor=mec,
            markerfacecolor=mfc,
        )

    ax.set_yscale("log")
    ax.set_xlim(0, 130)
    ax.set_ylim(1e4, 1e8)

    ax.set_xticks(X_TICKS)
    ax.set_xticklabels(X_LABELS)
    ax.xaxis.set_minor_locator(ticker.MultipleLocator(20))
    ax.tick_params(
        axis="both",
        which="major",
        direction="in",
        length=4,
        width=0.5,
        bottom=True,
        left=True,
        top=False,
        right=False,
        color="k",
    )
    ax.tick_params(
        axis="both",
        which="minor",
        direction="in",
        length=2.5,
        width=0.5,
        bottom=True,
        left=True,
        top=False,
        right=False,
        color="k",
    )

    ax.set_yticks([1e4, 1e5, 1e6, 1e7, 1e8])
    ax.set_yticklabels(["$10^4$", "", "$10^6$", "", "$10^8$"])
    ax.yaxis.set_minor_locator(
        ticker.LogLocator(base=10.0, subs=np.arange(2, 10) * 0.1, numticks=10)
    )
    ax.grid(True, linestyle="--", alpha=0.7, linewidth=0.3, color="gray")
    ax.grid(which="minor", linestyle="", alpha=0.7, linewidth=0.3, color="gray")

    ax.set_title(
        f"$\\it{{m/z}}$ {mz:.4f}",
        pad=10,
        fontsize=10,
        fontname="Arial",
        bbox=dict(
            facecolor="lightgray",
            alpha=0.5,
            edgecolor="none",
            boxstyle="round,pad=0.2",
        ),
    )
    ax.legend(
        loc="center left",
        bbox_to_anchor=(1.0, 0.5),
        fontsize=8,
        frameon=True,
        framealpha=0.7,
        edgecolor="0.8",
        labelspacing=0.8,
    )


def build_fig2(
    mz_list: list[float],
    plot_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    label_map: dict[str, str],
    cols: int = 4,
) -> plt.Figure:
    """Assemble the multi-panel Figure 2 layout."""
    n_rows = int(np.ceil(len(mz_list) / cols))
    fig = plt.figure(figsize=(8, 8))

    for idx, mz in enumerate(mz_list):
        col = idx % cols
        ax = fig.add_subplot(n_rows, cols, idx + 1)
        plot_mz_panel(ax, mz, plot_df, meta_df, label_map)
        if col != 0:
            ax.set_yticklabels([])

    plt.tight_layout()
    plt.subplots_adjust(right=0.75, bottom=0.12, hspace=0.4)
    fig.text(0.41, 0.08, "Time (min)", ha="center", fontsize=10, fontweight="normal")
    fig.text(
        0.01,
        0.55,
        "Area",
        va="center",
        rotation="vertical",
        fontsize=10,
        fontweight="normal",
    )
    return fig


excluded_list = list(EXCLUDE_CONFIG.keys())
df_plot_filtered = df_plot[~df_plot["label"].isin(excluded_list)].copy()
grouped_mz_labels_filtered = grouped_mz_labels[
    ~grouped_mz_labels["label"].isin(excluded_list)
].copy()

final_label_map = generate_label_map(df_plot, EXCLUDE_CONFIG)
final_label_map.update(CUSTOM_LABELS)

other_mzs = np.sort(
    df_plot_filtered[df_plot_filtered["mz"] != PARENT_MZ]["mz"].unique()
)
unified_mz_list = [PARENT_MZ] + list(other_mzs)

fig2 = build_fig2(
    mz_list=unified_mz_list,
    plot_df=df_plot_filtered,
    meta_df=grouped_mz_labels_filtered,
    label_map=final_label_map,
    cols=4,
)
plt.show()
os.makedirs(os.path.dirname(SAVE_PATH), exist_ok=True)
fig2.savefig(SAVE_PATH, dpi=600, format="tiff", bbox_inches="tight")