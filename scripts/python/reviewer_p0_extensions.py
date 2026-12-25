"""P0 Reviewer Revision Extensions (NOA Pre-Submission).

Executed in unified Python 3.12 (dmg-py312, RNG_SEED = 207):
  1. Disjoint gene-set verification (MC1) of intermediate transcriptional
     phenotypes along BOTH the OPC-OC axis and the AC-OPC axis:
       - Analysis A: Train L2 on Ranks 1-10 (30g) -> Evaluate axes on Ranks 11-20 (disjoint)
       - Analysis B: Train L2 on Ranks 11-20 (30g) -> Evaluate axes on Ranks 1-10 (disjoint)
       - Also check tumor-level monotonicity at min_cells >= 1, >= 20, >= 50.
  2. Complete 6-direction off-diagonal reassignment audit (MC2) across all 5
     annotation paradigms (cell-pooled from benchmark_confusion_matrices.tsv,
     plus tumor-equal-weighted 6-direction rates for the primary L2 model).
  3. GAD1-free Visium host-microenvironment covariate adjustment (MC7):
     removes GAD1 (OPC rank 11) from the neuronal covariate panel and recomputes
     Moran's I, BH-FDR, correlations, and neighborhood enrichment Z-scores.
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
from scipy.stats import mannwhitneyu, pearsonr, wilcoxon
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests

from inputs import DATA, RESULTS, TARGET_STATES, gene_matrix, normalize_shared, read_reference_metadata
from jessa_transfer import AUTHOR, AUTHOR_STATES, JESSA, MALIGNANCY, features as jessa_features, find as jessa_find
from state_analysis import RNG_SEED, matrix_sets

OUT = RESULTS / "reviewer_validation"
OUT.mkdir(parents=True, exist_ok=True)


def sample_weights(groups: np.ndarray, y: np.ndarray) -> np.ndarray:
    keys, combos = np.unique(np.column_stack([groups, y]).astype(str), axis=0, return_counts=True)
    counts = dict(zip(map(tuple, keys), combos))
    g_ids, g_cnts = np.unique(keys[:, 0], return_counts=True)
    g_states = dict(zip(g_ids, g_cnts))
    w = np.array([1.0 / (counts[(g, s)] * g_states[g]) for g, s in zip(groups, y)], dtype=float)
    w *= len(w) / w.sum()
    return w


def fit_and_predict_subset(x_ref, y_ref, g_ref, x_test, col_idx):
    scaler = StandardScaler()
    xr = scaler.fit_transform(x_ref[:, col_idx])
    xt = scaler.transform(x_test[:, col_idx])
    clf = LogisticRegression(C=1.0, max_iter=500, random_state=RNG_SEED)
    clf.fit(xr, y_ref, sample_weight=sample_weights(g_ref, y_ref))
    return clf.predict(xt)


def evaluate_axis(groups, y_true, y_pred, axis_score, left_state, right_state, pair_label, analysis_name):
    """Evaluate Stable left_state < Reassigned < Stable right_state on axis_score.
    For OPC->OC: left=OPC (author OPC, pred OPC), mid=OPC->OC (author OPC, pred OC), right=OC (author OC, pred OC).
    For AC->OPC: left=OPC (author OPC, pred OPC), mid=AC->OPC (author AC, pred OPC), right=AC (author AC, pred AC).
    """
    if pair_label == "OPC_to_OC":
        c_left = (y_true == "OPC") & (y_pred == "OPC")
        c_mid  = (y_true == "OPC") & (y_pred == "OC")
        c_right = (y_true == "OC") & (y_pred == "OC")
        names = ("Stable_OPC", "Reassigned_OPC_to_OC", "Stable_OC")
    elif pair_label == "AC_to_OPC":
        c_left = (y_true == "OPC") & (y_pred == "OPC")
        c_mid  = (y_true == "AC") & (y_pred == "OPC")
        c_right = (y_true == "AC") & (y_pred == "AC")
        names = ("Stable_OPC", "Reassigned_AC_to_OPC", "Stable_AC")
    else:
        raise ValueError(pair_label)

    cat = np.where(c_left, names[0], np.where(c_mid, names[1], np.where(c_right, names[2], "Other")))
    mask = cat != "Other"
    df = pd.DataFrame({"group": groups[mask], "cat": cat[mask], "score": axis_score[mask]})

    v1 = df.loc[df["cat"] == names[0], "score"].to_numpy()
    v2 = df.loc[df["cat"] == names[1], "score"].to_numpy()
    v3 = df.loc[df["cat"] == names[2], "score"].to_numpy()

    piv = df.groupby(["group", "cat"])["score"].median().unstack()
    cnt = df.groupby(["group", "cat"]).size().unstack(fill_value=0)
    for nm in names:
        if nm not in piv.columns:
            piv[nm] = np.nan
        if nm not in cnt.columns:
            cnt[nm] = 0

    rows = []
    for min_c in [1, 20, 50]:
        ok = (cnt[names[0]] >= min_c) & (cnt[names[1]] >= min_c) & (cnt[names[2]] >= min_c)
        sub_p = piv.loc[ok, list(names)].dropna()
        n_tum = len(sub_p)
        strict = int(((sub_p[names[0]] < sub_p[names[1]]) & (sub_p[names[1]] < sub_p[names[2]])).sum()) if n_tum else 0
        p12 = float(wilcoxon(sub_p[names[1]] - sub_p[names[0]], alternative="two-sided").pvalue) if n_tum >= 5 else np.nan
        p23 = float(wilcoxon(sub_p[names[2]] - sub_p[names[1]], alternative="two-sided").pvalue) if n_tum >= 5 else np.nan
        rows.append({
            "analysis": analysis_name,
            "axis": pair_label,
            "min_cells_per_cat": min_c,
            "n_left": int(len(v1)),
            "n_mid": int(len(v2)),
            "n_right": int(len(v3)),
            "med_left": float(np.median(v1)),
            "med_mid": float(np.median(v2)),
            "med_right": float(np.median(v3)),
            "evaluable_tumors": n_tum,
            "strictly_ordered_tumors": strict,
            "wilcoxon_p_left_mid": p12,
            "wilcoxon_p_mid_right": p23,
        })
    return rows, piv, cnt


def run_disjoint_axes():
    print("\n=== P0-1: DISJOINT GENE-SET AXIS VERIFICATION (OPC->OC & AC->OPC) ===")
    markers = pd.read_csv(RESULTS / "reference_markers.tsv", sep="\t")
    marker_genes = markers["gene"].to_list()
    g_idx = {g: i for i, g in enumerate(marker_genes)}

    # Load GSE184357 reference 60-gene matrix on exact 14,553 shared genes (matching jessa_transfer.py)
    import csv
    from inputs import read_validation_metadata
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

    ref_lin = pd.concat([f.loc[:, common] for f in ref_frames])
    ref_meta = ref_target.loc[ref_lin.index]
    ref_y = ref_meta["state"].to_numpy()
    ref_g = ref_meta["group"].to_numpy()
    ref_sums = ref_lin.to_numpy(dtype=np.float64).sum(axis=1)
    ref_m60 = np.log1p(ref_lin.loc[:, marker_genes].to_numpy(dtype=np.float64) * (1_000_000.0 / ref_sums)[:, None])

    # Load GSE210567 strict 41,927 10x cells 60-gene matrix
    q_blocks, q_meta_blocks = [], []
    m_pos = np.array([common.get_loc(g) for g in marker_genes], dtype=int)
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
        m_counts = sub[m_pos, :][:, strict_mask].T.toarray().astype(np.float64)
        m_log_cpm = np.log1p(m_counts * (1_000_000.0 / row_sums[strict_mask])[:, None])
        q_blocks.append(m_log_cpm)
        sel = data.loc[strict_mask]
        q_meta_blocks.append(pd.DataFrame({"group": row.group, "true_state": sel[AUTHOR].map(AUTHOR_STATES).to_numpy()}))

    q_m60 = np.vstack(q_blocks)
    q_meta = pd.concat(q_meta_blocks, ignore_index=True)
    q_y = q_meta["true_state"].to_numpy()
    q_g = q_meta["group"].to_numpy()
    assert len(q_meta) == 41927

    r1_10 = markers[markers["rank"] <= 10]
    r11_20 = markers[markers["rank"] > 10]

    cols_1_10 = np.array([g_idx[g] for g in r1_10["gene"]], dtype=int)
    cols_11_20 = np.array([g_idx[g] for g in r11_20["gene"]], dtype=int)
    cols_all = np.arange(len(marker_genes), dtype=int)

    def state_scores(mdf):
        return {st: q_m60[:, [g_idx[g] for g in mdf.loc[mdf["state"] == st, "gene"]]].mean(axis=1) for st in TARGET_STATES}

    sc_all = state_scores(markers)
    sc_1_10 = state_scores(r1_10)
    sc_11_20 = state_scores(r11_20)

    pred_all = fit_and_predict_subset(ref_m60, ref_y, ref_g, q_m60, cols_all)
    pred_1_10 = fit_and_predict_subset(ref_m60, ref_y, ref_g, q_m60, cols_1_10)
    pred_11_20 = fit_and_predict_subset(ref_m60, ref_y, ref_g, q_m60, cols_11_20)

    all_rows = []
    configs = [
        ("Primary_60g_coupled", pred_all, sc_all),
        ("Disjoint_A_TrainR1_10_EvalR11_20", pred_1_10, sc_11_20),
        ("Disjoint_B_TrainR11_20_EvalR1_10", pred_11_20, sc_1_10),
    ]
    for name, preds, sc in configs:
        oc_opc = sc["OC"] - sc["OPC"]
        ac_opc = sc["AC"] - sc["OPC"]
        r1, _, _ = evaluate_axis(q_g, q_y, preds, oc_opc, "OPC", "OC", "OPC_to_OC", name)
        r2, _, _ = evaluate_axis(q_g, q_y, preds, ac_opc, "OPC", "AC", "AC_to_OPC", name)
        all_rows.extend(r1 + r2)

    out_df = pd.DataFrame(all_rows)
    out_df.to_csv(OUT / "p0_disjoint_axis_verification.tsv", sep="\t", index=False)
    print(out_df.to_string(index=False))

    # Also compute tumor-equal-weighted 6-direction off-diagonal rates for Primary L2
    dir_rows = []
    for g in sorted(np.unique(q_g)):
        gm = q_g == g
        row = {"group": g}
        for true_st in TARGET_STATES:
            tm = gm & (q_y == true_st)
            n_t = int(tm.sum())
            for pred_st in TARGET_STATES:
                if pred_st != true_st:
                    row[f"{true_st}_to_{pred_st}"] = float((pred_all[tm] == pred_st).mean() * 100.0) if n_t >= 20 else np.nan
        dir_rows.append(row)
    dir_df = pd.DataFrame(dir_rows)
    dir_df.to_csv(OUT / "p0_primary_tumor_6dir_rates.tsv", sep="\t", index=False)
    print("\nPrimary L2 Tumor-Equal-Weighted 6-Direction Off-Diagonal Rates (tumors with >=20 cells in true state):")
    for col in [c for c in dir_df.columns if "_to_" in c]:
        vals = dir_df[col].dropna()
        print(f"  {col:12s}: mean = {vals.mean():5.2f}%, median = {vals.median():5.2f}% (n={len(vals)} tumors)")


def run_6dir_all_methods():
    print("\n=== P0-2: ALL 5 METHODS 6-DIRECTION OFF-DIAGONAL RATES (CELL-POOLED) ===")
    cm = pd.read_csv(RESULTS / "benchmark_confusion_matrices.tsv", sep="\t")
    sub = cm[cm["cohort"].str.contains("GSE210567", na=False)].copy()
    rows = []
    for method, grp in sub.groupby("method", sort=False):
        rec = {"method": method}
        for true_st in TARGET_STATES:
            sg = grp[grp["true_state"] == true_st]
            tot = sg["cells"].sum()
            for pred_st in TARGET_STATES:
                if pred_st != true_st:
                    cnt = sg.loc[sg["prediction"] == pred_st, "cells"].sum()
                    rec[f"{true_st}_to_{pred_st}_pct"] = float(cnt / tot * 100.0) if tot > 0 else np.nan
        rows.append(rec)
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "p0_benchmark_6dir_summary.tsv", sep="\t", index=False)
    print(out.to_string(index=False))


def run_visium_gad1_free():
    print("\n=== P0-3: VISIUM MICROENVIRONMENT SENSITIVITY (GAD1 REMOVED FROM NEURONAL PANEL) ===")
    markers = pd.read_csv(RESULTS / "reference_markers.tsv", sep="\t")
    # Verify zero overlap between 60-gene panel and microenvironment covariates
    panel_set = set(markers["gene"])
    microenv_panels = {
        "neuronal": ["SNAP25", "SYT1", "RBFOX3", "SLC17A7", "NEFL", "SYN1", "MAP2"],  # GAD1 removed!
        "immune": ["PTPRC", "C1QA", "C1QB", "C1QC", "AIF1", "TMEM119", "P2RY12", "CD68", "TYROBP"],
        "vascular": ["CLDN5", "PECAM1", "VWF", "FLT1", "KDR", "CDH5", "RGS5"],
    }
    cov_all = set().union(*microenv_panels.values())
    overlap = panel_set & cov_all
    assert len(overlap) == 0, f"Unexpected overlap: {overlap}"
    print(f"Verified 0 overlapping genes between 60-gene panel and {len(cov_all)} host-microenvironment genes.")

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
    moran_rows, z_mats = [], []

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

            lookup = {(r, c): i for i, (r, c) in enumerate(zip(positions["array_row"], positions["array_col"]))}
            edges = []
            for (row, col), start in lookup.items():
                for dr, dc in [(0, -2), (0, 2), (-1, -1), (-1, 1), (1, -1), (1, 1)]:
                    if (row + dr, col + dc) in lookup:
                        edges.append((start, lookup[(row + dr, col + dc)]))
            edges = np.asarray(edges, dtype=int)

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
                z_full_dict[st] = (res_full - res_full.mean()) / res_full.std()

                i_depth = moran_i(res_depth, edges)
                i_full = moran_i(res_full, edges)
                perm = np.array([moran_i(rng.permutation(res_full), edges) for _ in range(999)])
                p_val = float((1 + (perm >= i_full).sum()) / 1000)
                moran_rows.append({
                    "section": name,
                    "state": st,
                    "spots": int(len(positions)),
                    "moran_i_depth_only": i_depth,
                    "moran_i_depth_plus_microenv_noGAD1": i_full,
                    "perm_p_microenv": p_val,
                })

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
    z_stack = np.array(z_mats)
    nb_rows = []
    for i, si in enumerate(TARGET_STATES):
        for j, sj in enumerate(TARGET_STATES):
            vals = z_stack[:, i, j]
            nb_rows.append({"index_state": si, "neighbor_state": sj, "mean_z": float(vals.mean()), "min_z": float(vals.min()), "max_z": float(vals.max())})
    nb_df = pd.DataFrame(nb_rows)

    m_df.to_csv(OUT / "p0_visium_microenv_noGAD1_moran.tsv", sep="\t", index=False)
    nb_df.to_csv(OUT / "p0_visium_microenv_noGAD1_neighborhood.tsv", sep="\t", index=False)
    print(m_df.to_string(index=False))
    print("\nGAD1-free Visium Neighborhood Enrichment Z:")
    print(nb_df.to_string(index=False))


if __name__ == "__main__":
    run_disjoint_axes()
    run_6dir_all_methods()
    run_visium_gad1_free()
