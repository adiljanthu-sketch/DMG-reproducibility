"""Orthogonal validation analyses addressing Major Comments 2, 3, and 4.

Executed in the unified Python 3.12 environment (dmg-py312, RNG_SEED = 207):
  1. MC3: Continuous OPC-OC differentiation axis & transition-zone localization
          across 17 midline H3 K27M 10x tumors (n = 41,927 strict cells).
  2. MC2: Anti-circularity ablation benchmarks (removing 30 canonical glial
          markers AND strict ranks 11-20 only) on GSE227983 & GSE210567.
  3. MC4: Visium spatial host-microenvironment covariate adjustment (controlling
          for neuronal, myeloid/immune, and vascular signatures alongside depth)
          across GSM8294434, GSM8294435, and GSM8294436 (1,649 spots).
"""
from __future__ import annotations

import gzip
import io
import sqlite3
import tarfile
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from scipy.stats import binomtest, mannwhitneyu, pearsonr, rankdata, wilcoxon
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests

from inputs import DATA, RESULTS, TARGET_STATES, gene_matrix, normalize_shared, read_reference_metadata, read_validation_metadata
from jessa_transfer import AUTHOR, AUTHOR_STATES, JESSA, MALIGNANCY, features as jessa_features, find as jessa_find
from state_analysis import RNG_SEED, matrix_sets, summarize

OUT = RESULTS / "reviewer_validation"
OUT.mkdir(parents=True, exist_ok=True)

# 30 canonical glial lineage markers commonly used in published DMG/glioma annotations
CANONICAL_MARKERS = {
    "AC": {"GFAP", "AQP4", "VIM", "CLU", "SPARCL1", "APOE", "CD44", "MLC1", "S1PR1", "AGT"},
    "OC": {"MBP", "PLP1", "MOG", "MYRF", "CNP", "CLDN11", "BCAS1", "TF", "UGT8", "SIRT2"},
    "OPC": {"PDGFRA", "OLIG1", "SOX10", "ASCL1", "PCDH15", "LHFPL3", "MYT1", "CCND1", "COL9A1", "MMP16"},
}
ALL_CANONICAL = set().union(*CANONICAL_MARKERS.values())


def sample_weights(groups: np.ndarray, y: np.ndarray) -> np.ndarray:
    keys, combos = np.unique(np.column_stack([groups, y]).astype(str), axis=0, return_counts=True)
    counts = dict(zip(map(tuple, keys), combos))
    g_ids, g_cnts = np.unique(keys[:, 0], return_counts=True)
    g_states = dict(zip(g_ids, g_cnts))
    w = np.array([1.0 / (counts[(g, s)] * g_states[g]) for g, s in zip(groups, y)], dtype=float)
    w *= len(w) / w.sum()
    return w


def fit_and_predict_subset(x_ref: np.ndarray, y_ref: np.ndarray, g_ref: np.ndarray, x_test: np.ndarray, col_idx: np.ndarray) -> np.ndarray:
    scaler = StandardScaler()
    xr = scaler.fit_transform(x_ref[:, col_idx])
    xt = scaler.transform(x_test[:, col_idx])
    clf = LogisticRegression(C=1.0, max_iter=500, random_state=RNG_SEED)
    clf.fit(xr, y_ref, sample_weight=sample_weights(g_ref, y_ref))
    return clf.predict(xt)


# ==============================================================================
# PART 1 (MC3): Continuous OPC-OC Transition Axis across 17 Midline 10x Tumors
# ==============================================================================
def run_mc3_transition_axis():
    print("\n================ PART 1 (MC3): OPC-OC CONTINUOUS AXIS ================")
    con = sqlite3.connect(RESULTS / "DMG_public_resource.sqlite")
    preds = pd.read_sql_query(
        'SELECT "group", author_label, prediction, AC_score, OC_score, OPC_score FROM gse210567_predictions',
        con,
    )
    con.close()

    sub = preds[preds["author_label"].isin(["OPC", "Oligodendrocytes"])].copy()
    sub["oc_minus_opc"] = sub["OC_score"] - sub["OPC_score"]
    sub["cat"] = np.where(
        (sub["author_label"] == "OPC") & (sub["prediction"] == "OPC"), "Stable_OPC",
        np.where(
            (sub["author_label"] == "OPC") & (sub["prediction"] == "OC"), "Reassigned_OPC_to_OC",
            np.where(
                (sub["author_label"] == "Oligodendrocytes") & (sub["prediction"] == "OC"), "Stable_OC",
                "Other",
            ),
        ),
    )
    sub = sub[sub["cat"] != "Other"].copy()

    # Cell-level summary
    rows = []
    for cat in ["Stable_OPC", "Reassigned_OPC_to_OC", "Stable_OC"]:
        v = sub.loc[sub["cat"] == cat, "oc_minus_opc"].to_numpy()
        rows.append({
            "category": cat,
            "cells": int(len(v)),
            "median": float(np.median(v)),
            "q25": float(np.quantile(v, 0.25)),
            "q75": float(np.quantile(v, 0.75)),
            "mean": float(np.mean(v)),
            "sd": float(np.std(v)),
        })
    cell_df = pd.DataFrame(rows)

    v1 = sub.loc[sub["cat"] == "Stable_OPC", "oc_minus_opc"].to_numpy()
    v2 = sub.loc[sub["cat"] == "Reassigned_OPC_to_OC", "oc_minus_opc"].to_numpy()
    v3 = sub.loc[sub["cat"] == "Stable_OC", "oc_minus_opc"].to_numpy()
    u12 = mannwhitneyu(v1, v2)
    u23 = mannwhitneyu(v2, v3)
    # Rank-biserial effect size (equivalent to Cliff's delta = 2U/(n1*n2) - 1)
    rb12 = float(1.0 - 2.0 * u12.statistic / (len(v1) * len(v2)))
    rb23 = float(1.0 - 2.0 * u23.statistic / (len(v2) * len(v3)))

    # Tumor-level medians (strictly paired across evaluable tumors)
    t_piv = sub.groupby(["group", "cat"])["oc_minus_opc"].median().unstack()
    t_cnt = sub.groupby(["group", "cat"]).size().unstack(fill_value=0)
    t_valid = t_piv.dropna(subset=["Stable_OPC", "Reassigned_OPC_to_OC", "Stable_OC"]).copy()
    t_valid["n_Stable_OPC"] = t_cnt.loc[t_valid.index, "Stable_OPC"]
    t_valid["n_Reassigned"] = t_cnt.loc[t_valid.index, "Reassigned_OPC_to_OC"]
    t_valid["n_Stable_OC"] = t_cnt.loc[t_valid.index, "Stable_OC"]
    t_valid["strict_ordered"] = (
        (t_valid["Stable_OPC"] < t_valid["Reassigned_OPC_to_OC"])
        & (t_valid["Reassigned_OPC_to_OC"] < t_valid["Stable_OC"])
    )

    w12 = wilcoxon(t_valid["Reassigned_OPC_to_OC"] - t_valid["Stable_OPC"])
    w23 = wilcoxon(t_valid["Stable_OC"] - t_valid["Reassigned_OPC_to_OC"])

    cell_df.to_csv(OUT / "mc3_cell_axis_summary.tsv", sep="\t", index=False)
    t_valid.reset_index().to_csv(OUT / "mc3_tumor_axis_medians.tsv", sep="\t", index=False)

    print(cell_df.to_string(index=False))
    print(f"Cell Mann-Whitney U: Stable_OPC vs Reassigned P={u12.pvalue:.2e} (Cliff delta={rb12:+.3f})")
    print(f"Cell Mann-Whitney U: Reassigned vs Stable_OC  P={u23.pvalue:.2e} (Cliff delta={rb23:+.3f})")
    print(
        f"Tumor-level strict ordering: {int(t_valid['strict_ordered'].sum())}/{len(t_valid)} tumors "
        f"(Paired Wilcoxon: OPC vs Reassigned P={w12.pvalue:.2e}; Reassigned vs OC P={w23.pvalue:.2e})"
    )


# ==============================================================================
# PART 2 (MC2): Anti-Circularity Ablation (Non-Canonical & Ranks 11-20 Only)
# ==============================================================================
def run_mc2_ablation():
    print("\n================ PART 2 (MC2): ANTI-CIRCULARITY ABLATION ================")
    markers = pd.read_csv(RESULTS / "reference_markers.tsv", sep="\t")
    markers["is_canonical"] = markers["gene"].isin(ALL_CANONICAL)
    markers["rank_in_state"] = markers.groupby("state").cumcount() + 1

    print("Canonical marker overlap in 60-gene panel:")
    for st in TARGET_STATES:
        sub = markers[markers["state"] == st]
        print(f"  {st}: {int(sub['is_canonical'].sum())}/{len(sub)} canonical removed -> {int((~sub['is_canonical']).sum())} non-canonical retained")

    panel_sets = {
        "Full_60_genes": markers,
        "NonCanonical_30_genes": markers[~markers["is_canonical"]],
        "Ranks_11_to_20_only_30_genes": markers[markers["rank_in_state"] > 10],
    }

    # --- 2A. GSE227983 Smart-seq2 scale audit & AUROC ---
    _, _, ref, val, genes, x_ref, x_val = matrix_sets(harmonize=True)
    _, _, _, _, _, x_ref_mix, x_val_mix = matrix_sets(harmonize=False)
    y_ref = ref["state"].to_numpy()
    g_ref = ref["group"].to_numpy()
    y_val = val["state"].to_numpy()
    g_val = val["sampleid"].to_numpy()
    gene_to_idx = {g: i for i, g in enumerate(genes)}

    gse227_rows = []
    for pname, mdf in panel_sets.items():
        cols = np.array([gene_to_idx[g] for g in mdf["gene"] if g in gene_to_idx], dtype=int)
        pred_harm = fit_and_predict_subset(x_ref, y_ref, g_ref, x_val, cols)
        pred_mix = fit_and_predict_subset(x_ref_mix, y_ref, g_ref, x_val_mix, cols)
        sc_h = summarize(pd.DataFrame({"group": g_val, "true_state": y_val, "prediction": pred_harm}))[0]
        sc_m = summarize(pd.DataFrame({"group": g_val, "true_state": y_val, "prediction": pred_mix}))[0]
        # Rank AUROCs on GSE227983 using ONLY this ablated panel
        xv_sub = x_val[:, cols]
        va_ranks = rankdata(xv_sub, method="average", axis=1) / xv_sub.shape[1]
        col_lookup = {g: j for j, g in enumerate([g for g in mdf["gene"] if g in gene_to_idx])}
        aucs = {}
        for st in TARGET_STATES:
            st_cols = [col_lookup[g] for g in mdf.loc[mdf["state"] == st, "gene"] if g in col_lookup]
            score = va_ranks[:, st_cols].mean(axis=1)
            aucs[st] = float(roc_auc_score((y_val == st).astype(int), score))
        gse227_rows.append({
            "panel": pname,
            "n_genes": int(len(cols)),
            "unharm_f1": sc_m["patient_weighted_macro_f1"],
            "harm_f1": sc_h["patient_weighted_macro_f1"],
            "harm_lo": sc_h["macro_f1_lower"],
            "harm_hi": sc_h["macro_f1_upper"],
            "delta_f1": sc_h["patient_weighted_macro_f1"] - sc_m["patient_weighted_macro_f1"],
            "auroc_AC": aucs["AC"],
            "auroc_OC": aucs["OC"],
            "auroc_OPC": aucs["OPC"],
        })
    gse227_df = pd.DataFrame(gse227_rows)
    gse227_df.to_csv(OUT / "mc2_gse227983_ablation.tsv", sep="\t", index=False)
    print("\nGSE227983 Ablation Results:")
    print(gse227_df.to_string(index=False))

    # --- 2B. GSE210567 10x Genomics (17 midline tumors, 41,927 strict cells) ---
    del x_ref_mix, x_val_mix
    import csv
    meta_jessa = pd.read_csv(RESULTS / "jessa_inventory.tsv", sep="\t")
    selected = meta_jessa[meta_jessa.included].copy()
    ref_all = read_reference_metadata()
    ref_target = ref_all[ref_all["state"].ne("")].copy()
    val_all = read_validation_metadata()
    val_ids = val_all.index[val_all["state"].ne("")]
    with gzip.open(DATA / "GSE227983_tumor_ss2_tpm.csv.gz", "rt", newline="") as handle:
        records = csv.reader(handle)
        header = next(records)
        assert set(val_ids).issubset(header)
        names = pd.Index([row[0].strip().upper() for row in records])
    common = names[(names != "") & ~names.duplicated(keep=False)]
    ref_frames = []
    for mode in ("fresh", "frozen"):
        cells = ref_target.index[ref_target["preparation"].eq(mode)]
        f = gene_matrix(f"GSE184357_counts_{mode}_postFilter.txt.gz", cells)
        ref_frames.append(f)
        common = f.columns.intersection(common, sort=False)
    for accession in selected.accession:
        common = common.intersection(jessa_features(accession)[1], sort=False)
    assert len(common) == 14553, len(common)

    marker_genes = markers["gene"].tolist()
    ref_lin = pd.concat([f.loc[:, common] for f in ref_frames])
    ref_meta = ref_target.loc[ref_lin.index]
    ref_y10 = ref_meta["state"].to_numpy()
    ref_g10 = ref_meta["group"].to_numpy()
    # Normalize reference to log1p(CPM over 14,553 shared genes) and keep 60 marker columns
    ref_sums = ref_lin.to_numpy(dtype=np.float64).sum(axis=1)
    ref_m60 = np.log1p(ref_lin.loc[:, marker_genes].to_numpy(dtype=np.float64) * (1_000_000.0 / ref_sums)[:, None])

    # Load 60 marker columns for all 41,927 strict 10x cells normalized to log1p(CPM over 14,553 shared genes)
    q_blocks = []
    q_meta_blocks = []
    m_pos_in_common = np.array([common.get_loc(g) for g in marker_genes], dtype=int)
    for row in selected.itertuples(index=False):
        gsm = row.accession
        feat_names, _ = jessa_features(gsm)
        barcodes = pd.read_csv(jessa_find(gsm, "barcodes.tsv"), sep="\t", header=None, dtype=str)[0]
        data = pd.read_csv(jessa_find(gsm, "metadata.NG2022.tsv"), sep="\t", keep_default_na=False).set_index("Cell_barcode").reindex(barcodes)
        feat_pos = pd.Series(feat_names.index[feat_names.isin(common)], index=feat_names[feat_names.isin(common)])
        mtx_file, = JESSA.glob(f"{gsm}_*_matrix.mtx.gz")
        mat = mmread(mtx_file).tocsr()
        sub = mat[feat_pos.loc[common].to_numpy(), :]
        row_sums = np.asarray(sub.sum(axis=0)).ravel().astype(np.float64)
        strict_mask = (
            data[MALIGNANCY].eq("Malignant").to_numpy()
            & (row_sums > 0)
            & data[AUTHOR].isin(AUTHOR_STATES).to_numpy()
        )
        m_counts = sub[m_pos_in_common, :][:, strict_mask].T.toarray().astype(np.float64)
        m_log_cpm = np.log1p(m_counts * (1_000_000.0 / row_sums[strict_mask])[:, None])
        q_blocks.append(m_log_cpm)
        sel = data.loc[strict_mask]
        q_meta_blocks.append(pd.DataFrame({"group": row.group, "true_state": sel[AUTHOR].map(AUTHOR_STATES).to_numpy()}))

    q_m60 = np.vstack(q_blocks)
    q_meta = pd.concat(q_meta_blocks, ignore_index=True)
    q_y10 = q_meta["true_state"].to_numpy()
    q_g10 = q_meta["group"].to_numpy()
    assert len(q_meta) == 41927, len(q_meta)
    g10_idx = {g: i for i, g in enumerate(marker_genes)}
    ref_x10, q_x10 = ref_m60, q_m60

    t10_rows = []
    enr_rows = []
    rng = np.random.default_rng(RNG_SEED)

    for pname, mdf in panel_sets.items():
        cols = np.array([g10_idx[g] for g in mdf["gene"] if g in g10_idx], dtype=int)
        preds10 = fit_and_predict_subset(ref_x10, ref_y10, ref_g10, q_x10, cols)
        sc10 = summarize(pd.DataFrame({"group": q_g10, "true_state": q_y10, "prediction": preds10}))[0]
        opc_mask = q_y10 == "OPC"
        ac_mask = q_y10 == "AC"
        oc_mask = q_y10 == "OC"
        t10_rows.append({
            "panel": pname,
            "n_genes": int(len(cols)),
            "macro_f1": sc10["patient_weighted_macro_f1"],
            "ci_lo": sc10["macro_f1_lower"],
            "ci_hi": sc10["macro_f1_upper"],
            "opc_to_oc_pct": float((preds10[opc_mask] == "OC").mean() * 100.0),
            "oc_to_ac_pct": float((preds10[oc_mask] == "AC").mean() * 100.0),
            "ac_to_oc_pct": float((preds10[ac_mask] == "OC").mean() * 100.0),
        })

        # 3x3 within-tumor enrichment using ONLY this ablated marker panel
        st_scores = {}
        for st in TARGET_STATES:
            scols = [g10_idx[g] for g in mdf.loc[mdf["state"] == st, "gene"] if g in g10_idx]
            st_scores[st] = q_x10[:, scols].mean(axis=1)

        uniq_groups = np.unique(q_g10)
        for auth_st in TARGET_STATES:
            for prog_st in TARGET_STATES:
                deltas = []
                for g in uniq_groups:
                    gm = q_g10 == g
                    t_m = gm & (q_y10 == auth_st)
                    o_m = gm & (q_y10 != auth_st)
                    if t_m.sum() >= 20 and o_m.sum() >= 20:
                        deltas.append(float(st_scores[prog_st][t_m].mean() - st_scores[prog_st][o_m].mean()))
                arr = np.array(deltas, dtype=float)
                pos = int((arr > 0).sum())
                n_g = int(len(arr))
                boots = np.array([arr[rng.integers(0, n_g, size=n_g)].mean() for _ in range(2000)])
                enr_rows.append({
                    "panel": pname,
                    "author_state": auth_st,
                    "marker_program": prog_st,
                    "groups": n_g,
                    "positive_groups": pos,
                    "mean_delta": float(arr.mean()),
                    "ci_lo": float(np.quantile(boots, 0.025)),
                    "ci_hi": float(np.quantile(boots, 0.975)),
                    "sign_p": float(binomtest(pos, n_g, 0.5).pvalue),
                })

    t10_df = pd.DataFrame(t10_rows)
    enr_df = pd.DataFrame(enr_rows)
    t10_df.to_csv(OUT / "mc2_gse210567_transfer_ablation.tsv", sep="\t", index=False)
    enr_df.to_csv(OUT / "mc2_gse210567_enrichment_ablation.tsv", sep="\t", index=False)
    print("\nGSE210567 10x Transfer Ablation Results:")
    print(t10_df.to_string(index=False))
    print("\nGSE210567 10x Within-Tumor Matched-Diagonal Enrichment (Ablation):")
    print(enr_df[enr_df["author_state"] == enr_df["marker_program"]].to_string(index=False))


# ==============================================================================
# PART 3 (MC4): Visium Host Microenvironment Covariate Adjustment
# ==============================================================================
def run_mc4_visium_microenv():
    print("\n================ PART 3 (MC4): VISIUM MICROENVIRONMENT SENSITIVITY ================")
    markers = pd.read_csv(RESULTS / "reference_markers.tsv", sep="\t")
    microenv_panels = {
        "neuronal": ["SNAP25", "SYT1", "RBFOX3", "SLC17A7", "GAD1", "NEFL", "SYN1", "MAP2"],
        "immune": ["PTPRC", "C1QA", "C1QB", "C1QC", "AIF1", "TMEM119", "P2RY12", "CD68", "TYROBP"],
        "vascular": ["CLDN5", "PECAM1", "VWF", "FLT1", "KDR", "CDH5", "RGS5"],
    }

    def archive_data(archive, filename):
        with archive.extractfile(filename) as handle:
            return gzip.decompress(handle.read())

    def moran_i(values, edges):
        c = values - values.mean()
        denom = float(np.dot(c, c))
        if not len(edges) or denom == 0:
            return np.nan
        return float(len(values) * np.sum(c[edges[:, 0]] * c[edges[:, 1]]) / (len(edges) * denom))

    rng = np.random.default_rng(RNG_SEED)
    moran_rows = []
    corr_rows = []
    z_mats = []

    with tarfile.open(DATA / "GSE268577_RAW.tar", "r") as archive:
        keys = sorted(ref.split("_matrix.mtx.gz")[0] for ref in archive.getnames() if ref.endswith("_matrix.mtx.gz"))
        for prefix in keys:
            genes = pd.read_csv(io.BytesIO(archive_data(archive, prefix + "_features.tsv.gz")), sep="\t", header=None, dtype=str, keep_default_na=False)
            barcodes = pd.read_csv(io.BytesIO(archive_data(archive, prefix + "_barcodes.tsv.gz")), sep="\t", header=None)[0]
            pos = pd.read_csv(io.BytesIO(archive_data(archive, prefix + "_tissue_positions.csv.gz"))).set_index("barcode")
            counts = mmread(io.BytesIO(archive_data(archive, prefix + "_matrix.mtx.gz"))).T.tocsr()
            full = pos.loc[barcodes].copy()
            umi_sum = np.asarray(counts.sum(axis=1)).ravel()
            feat_cnt = counts.getnnz(axis=1)
            target = (full["in_tissue"].to_numpy() == 1) & (umi_sum >= 100) & (feat_cnt >= 50)
            count_rows = counts[target]
            positions = full.loc[target].copy()
            name = prefix.split("_")[0]
            symbols = genes[1].str.strip().str.upper().to_numpy()
            norm = sparse.diags(10000.0 / umi_sum[target])

            # Hexagonal first-order edges
            lookup = {(r, c): i for i, (r, c) in enumerate(zip(positions["array_row"], positions["array_col"]))}
            edges = []
            for (row, col), start in lookup.items():
                for dr, dc in [(0, -2), (0, 2), (-1, -1), (-1, 1), (1, -1), (1, 1)]:
                    if (row + dr, col + dc) in lookup:
                        edges.append((start, lookup[(row + dr, col + dc)]))
            edges = np.asarray(edges, dtype=int)

            # Compute host microenvironment covariate scores
            def panel_score(gene_list):
                arrs = []
                for g in gene_list:
                    found = np.flatnonzero(symbols == g)
                    if len(found):
                        raw = np.asarray(count_rows[:, found].sum(axis=1)).ravel()
                        if raw.sum() > 0:
                            v = np.log1p(norm @ raw)
                            if v.std() > 0:
                                arrs.append((v - v.mean()) / v.std())
                return np.vstack(arrs).mean(axis=0) if arrs else np.zeros(len(positions))

            cov_depth = np.column_stack((np.ones(len(positions)), np.log1p(umi_sum[target]), np.log1p(feat_cnt[target])))
            cov_full = np.column_stack((
                cov_depth,
                panel_score(microenv_panels["neuronal"]),
                panel_score(microenv_panels["immune"]),
                panel_score(microenv_panels["vascular"]),
            ))

            z_full_dict = {}
            for st in TARGET_STATES:
                panel = markers.loc[markers["state"].eq(st), "gene"].to_list()
                raw_sc = panel_score(panel)
                res_depth = raw_sc - cov_depth @ np.linalg.lstsq(cov_depth, raw_sc, rcond=None)[0]
                res_full = raw_sc - cov_full @ np.linalg.lstsq(cov_full, raw_sc, rcond=None)[0]
                z_full = (res_full - res_full.mean()) / res_full.std()
                z_full_dict[st] = z_full

                i_depth = moran_i(res_depth, edges)
                i_full = moran_i(res_full, edges)
                perm = np.array([moran_i(rng.permutation(res_full), edges) for _ in range(999)])
                p_val = float((1 + (perm >= i_full).sum()) / 1000)
                moran_rows.append({
                    "section": name,
                    "state": st,
                    "spots": int(len(positions)),
                    "moran_i_depth_only": i_depth,
                    "moran_i_depth_plus_microenv": i_full,
                    "perm_p_microenv": p_val,
                })

            r_oc_opc, p1 = pearsonr(z_full_dict["OC"], z_full_dict["OPC"])
            r_ac_opc, p2 = pearsonr(z_full_dict["AC"], z_full_dict["OPC"])
            corr_rows.append({"section": name, "oc_opc_r": r_oc_opc, "oc_opc_p": p1, "ac_opc_r": r_ac_opc, "ac_opc_p": p2})

            # Neighborhood enrichment Z-scores on depth+microenv residuals
            dom = np.argmax(np.column_stack([z_full_dict["AC"], z_full_dict["OC"], z_full_dict["OPC"]]), axis=1)
            n_sp = len(dom)
            W = np.zeros((n_sp, n_sp), dtype=float)
            W[edges[:, 0], edges[:, 1]] = 1.0

            def cnt_mat(lbl):
                M = np.zeros((3, 3), dtype=float)
                for i in range(3):
                    ei = (lbl == i).astype(float)
                    for j in range(3):
                        ej = (lbl == j).astype(float)
                        M[i, j] = ei @ W @ ej
                return M

            obs = cnt_mat(dom)
            perms = np.array([cnt_mat(rng.permutation(dom)) for _ in range(999)])
            Z = (obs - perms.mean(axis=0)) / np.maximum(perms.std(axis=0), 1e-9)
            z_mats.append(Z)

    m_df = pd.DataFrame(moran_rows)
    m_df["fdr_bh_microenv"] = multipletests(m_df["perm_p_microenv"], method="fdr_bh")[1]
    c_df = pd.DataFrame(corr_rows)

    z_stack = np.array(z_mats)
    nb_rows = []
    for i, si in enumerate(TARGET_STATES):
        for j, sj in enumerate(TARGET_STATES):
            vals = z_stack[:, i, j]
            nb_rows.append({"index_state": si, "neighbor_state": sj, "mean_z": float(vals.mean()), "min_z": float(vals.min()), "max_z": float(vals.max())})
    nb_df = pd.DataFrame(nb_rows)

    m_df.to_csv(OUT / "mc4_visium_microenv_moran.tsv", sep="\t", index=False)
    c_df.to_csv(OUT / "mc4_visium_microenv_corr.tsv", sep="\t", index=False)
    nb_df.to_csv(OUT / "mc4_visium_microenv_neighborhood.tsv", sep="\t", index=False)

    print("\nVisium Depth-only vs Depth+Microenvironment Moran's I:")
    print(m_df.to_string(index=False))
    print("\nVisium Depth+Microenv Spot Correlations:")
    print(c_df.to_string(index=False))
    print("\nVisium Depth+Microenv Neighborhood Enrichment Z:")
    print(nb_df.to_string(index=False))


if __name__ == "__main__":
    run_mc3_transition_axis()
    run_mc2_ablation()
    run_mc4_visium_microenv()
    print("\nAll three reviewer validation analyses completed successfully!")
