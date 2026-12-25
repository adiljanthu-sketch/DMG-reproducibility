"""Cross-algorithm benchmark for DMG single-cell state transfer.

Compares multiple mainstream single-cell annotation paradigms against the primary
60-gene L2 logistic regression model under strictly matched cell populations,
gene universes, and patient-group-weighted macro F1 (2,000 group bootstraps):

1. Primary L2-LR (60-gene locked panel, exact pipeline reproduction)
2. CellTypist (regularized logistic regression with feature selection; Science 2022)
3. Scanpy ingest (PCA latent-space projection + kNN transfer; Genome Biol 2018)
4. Harmony-kNN (Harmony batch-corrected PCA latent space + cosine kNN; Nat Methods 2019)
5. Spearman-centroid (SingleR-style rank-correlation classifier; mechanistic control)

Benchmarked on:
  A. GSE227983 (Smart-seq2 external cohort, 8 tumors, 780 3-state cells):
     - Unharmonized (naive standard log1p(CP10K) applied directly to mislabeled TPM file)
     - Harmonized (decoded via expm1 -> shared-gene CP10K + log1p)
  B. GSE210567 (Jessa 10x cohort, 17 midline H3 K27M tumors, 41,927 strict 3-state cells):
     - Cross-platform transfer performance, per-state recall, and OPC -> OC reassignment rate.
"""
from __future__ import annotations

import os
import warnings
from pathlib import Path
from time import perf_counter

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

warnings.filterwarnings("ignore")

import anndata as ad
import celltypist
import harmonypy as hm
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.io import mmread
from scipy.stats import rankdata
from sklearn.metrics import confusion_matrix
from sklearn.neighbors import KNeighborsClassifier

from inputs import (
    DATA,
    RESULTS,
    TARGET_STATES,
    gene_matrix,
    normalize_shared,
    read_reference_metadata,
    read_validation_metadata,
)
from state_analysis import RNG_SEED, matrix_sets, predict as lr_predict, summarize, train as lr_train
from jessa_transfer import AUTHOR, AUTHOR_STATES, JESSA, MALIGNANCY, features as jessa_features, find as jessa_find

CLASS = np.array(TARGET_STATES)


def normalize_cp10k_log1p(matrix: np.ndarray) -> np.ndarray:
    """Normalize linear counts/abundances to CP10K + log1p (CellTypist / Scanpy standard)."""
    x = np.asarray(matrix, dtype=np.float32).copy()
    sums = x.sum(axis=1, dtype=np.float64)
    assert (sums > 0).all()
    x *= (10_000.0 / sums).astype(np.float32)[:, None]
    np.log1p(x, out=x)
    return x


def make_adata(x: np.ndarray, obs: pd.DataFrame, genes: pd.Index) -> ad.AnnData:
    adata = ad.AnnData(X=np.asarray(x, dtype=np.float32), obs=obs.copy())
    adata.var_names = pd.Index(genes.astype(str))
    return adata


def train_celltypist_model(ref_x: np.ndarray, ref_y: np.ndarray, genes: pd.Index):
    """Train CellTypist once on reference (log1p CP10K) with deterministic seed."""
    np.random.seed(RNG_SEED)
    ad_ref = make_adata(ref_x, pd.DataFrame({"state": ref_y}), genes)
    return celltypist.train(
        ad_ref,
        labels="state",
        n_jobs=2,
        feature_selection=True,
        use_SGD=False,
        check_expression=True,
        random_state=RNG_SEED,
    )


def predict_celltypist(model, query_x: np.ndarray, genes: pd.Index) -> np.ndarray:
    ad_qry = make_adata(query_x, pd.DataFrame(index=[f"c{i}" for i in range(len(query_x))]), genes)
    res = celltypist.annotate(ad_qry, model=model, majority_voting=False)
    return res.predicted_labels["predicted_labels"].to_numpy(dtype=str)


def select_hvg_indices(ref_x: np.ndarray, n_top: int = 2000) -> np.ndarray:
    """Select top variable genes on reference (log1p CP10K) via Seurat-like dispersion/variance."""
    ad_ref = ad.AnnData(X=np.asarray(ref_x, dtype=np.float32))
    sc.pp.highly_variable_genes(ad_ref, n_top_genes=min(n_top, ref_x.shape[1]), flavor="seurat")
    hvg = np.flatnonzero(ad_ref.var["highly_variable"].to_numpy())
    return hvg


def run_scanpy_ingest(
    ref_x: np.ndarray,
    ref_y: np.ndarray,
    query_x: np.ndarray,
    genes: pd.Index,
    hvg_idx: np.ndarray,
    n_pcs: int = 30,
) -> np.ndarray:
    """Run Scanpy PCA + neighbors + ingest reference mapping."""
    ad_ref = make_adata(ref_x[:, hvg_idx], pd.DataFrame({"state": pd.Categorical(ref_y, categories=TARGET_STATES)}), genes[hvg_idx])
    ad_qry = make_adata(query_x[:, hvg_idx], pd.DataFrame(index=[f"q{i}" for i in range(len(query_x))]), genes[hvg_idx])
    sc.pp.pca(ad_ref, n_comps=n_pcs, random_state=RNG_SEED)
    sc.pp.neighbors(ad_ref, n_neighbors=15, n_pcs=n_pcs, random_state=RNG_SEED)
    sc.tl.ingest(ad_qry, ad_ref, obs="state", embedding_method="pca")
    return ad_qry.obs["state"].astype(str).to_numpy()


def run_harmony_knn(
    ref_x: np.ndarray,
    ref_y: np.ndarray,
    ref_batch: np.ndarray,
    query_x: np.ndarray,
    query_batch: np.ndarray,
    genes: pd.Index,
    hvg_idx: np.ndarray,
    n_pcs: int = 30,
    n_neighbors: int = 15,
) -> np.ndarray:
    """Joint PCA -> Harmony batch alignment (by cohort/sample) -> distance-weighted cosine kNN."""
    x_all = np.vstack([ref_x[:, hvg_idx], query_x[:, hvg_idx]]).astype(np.float32)
    meta_all = pd.DataFrame({
        "cohort": np.concatenate([np.repeat("ref", len(ref_x)), np.repeat("query", len(query_x))]),
        "sample": np.concatenate([ref_batch.astype(str), query_batch.astype(str)]),
    })
    ad_all = ad.AnnData(X=x_all, obs=meta_all)
    sc.pp.scale(ad_all, max_value=10)
    sc.pp.pca(ad_all, n_comps=n_pcs, random_state=RNG_SEED)
    pcs = ad_all.obsm["X_pca"].astype(np.float64)
    ho = hm.run_harmony(pcs, meta_all, ["cohort", "sample"], random_state=RNG_SEED, max_iter_harmony=20, verbose=False)
    z = np.asarray(ho.Z_corr)
    if z.shape[0] == n_pcs and z.shape[1] == len(meta_all):
        z = z.T
    z_ref = z[: len(ref_x)]
    z_qry = z[len(ref_x) :]
    knn = KNeighborsClassifier(n_neighbors=n_neighbors, weights="distance", metric="cosine")
    knn.fit(z_ref, ref_y)
    return knn.predict(z_qry).astype(str)


def run_spearman_centroid(
    ref_x: np.ndarray,
    ref_y: np.ndarray,
    query_x: np.ndarray,
    feature_idx: np.ndarray,
) -> np.ndarray:
    """SingleR-style nonparametric Spearman rank correlation to reference state centroids."""
    xr = ref_x[:, feature_idx]
    xq = query_x[:, feature_idx]
    centroids = np.vstack([xr[ref_y == s].mean(axis=0) for s in TARGET_STATES])
    c_ranks = rankdata(centroids, method="average", axis=1)
    c_ranks -= c_ranks.mean(axis=1, keepdims=True)
    c_ranks /= np.maximum(np.linalg.norm(c_ranks, axis=1, keepdims=True), 1e-12)

    preds = np.empty(len(xq), dtype="U3")
    batch_size = 4096
    for start in range(0, len(xq), batch_size):
        end = min(start + batch_size, len(xq))
        q_ranks = rankdata(xq[start:end], method="average", axis=1)
        q_ranks -= q_ranks.mean(axis=1, keepdims=True)
        q_ranks /= np.maximum(np.linalg.norm(q_ranks, axis=1, keepdims=True), 1e-12)
        corr = q_ranks @ c_ranks.T
        preds[start:end] = CLASS[np.argmax(corr, axis=1)]
    return preds


def paired_delta_ci(
    df_a: pd.DataFrame, df_b: pd.DataFrame, seed: int = RNG_SEED, trials: int = 2000
) -> tuple[float, float, float]:
    """Paired group-level bootstrap CI for (harmonized - unharmonized) macro F1."""
    from state_analysis import cf_score

    groups = sorted(df_a["group"].unique())
    mats_a, mats_b = [], []
    for g in groups:
        fa = df_a[df_a["group"] == g]
        fb = df_b[df_b["group"] == g]
        ma = confusion_matrix(fa["true_state"], fa["prediction"], labels=CLASS)
        mb = confusion_matrix(fb["true_state"], fb["prediction"], labels=CLASS)
        mats_a.append(ma / ma.sum())
        mats_b.append(mb / mb.sum())
    mats_a = np.stack(mats_a)
    mats_b = np.stack(mats_b)
    point = cf_score(mats_a.sum(0))[0] - cf_score(mats_b.sum(0))[0]
    rng = np.random.default_rng(seed)
    deltas = []
    for draw in rng.integers(0, len(groups), size=(trials, len(groups))):
        ma = mats_a[draw].sum(0)
        mb = mats_b[draw].sum(0)
        if all(ma.sum(1) > 0) and all(mb.sum(1) > 0):
            deltas.append(cf_score(ma)[0] - cf_score(mb)[0])
    lo, hi = np.quantile(deltas, [0.025, 0.975])
    return float(point), float(lo), float(hi)


def benchmark_gse227983() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    print("\n=== [Part A] GSE227983 Scale-Mismatch Benchmark ===", flush=True)
    ref_all = read_reference_metadata()
    val_all = read_validation_metadata()
    ref_target = ref_all[ref_all["state"].ne("")].copy()
    val_target = val_all[val_all["state"].ne("")].copy()
    fresh = ref_target[ref_target["preparation"].eq("fresh")]
    frozen = ref_target[ref_target["preparation"].eq("frozen")]

    ref_fresh = gene_matrix("GSE184357_counts_fresh_postFilter.txt.gz", fresh.index)
    ref_frozen = gene_matrix("GSE184357_counts_frozen_postFilter.txt.gz", frozen.index)
    val_decoded = gene_matrix("GSE227983_tumor_ss2_tpm.csv.gz", val_target.index, sep=",", scale="log1p")
    val_raw_mislabeled = gene_matrix("GSE227983_tumor_ss2_tpm.csv.gz", val_target.index, sep=",", scale="linear")

    common = ref_fresh.columns.intersection(ref_frozen.columns, sort=False).intersection(val_decoded.columns, sort=False)
    assert len(common) == 14640, len(common)

    ref_lin = pd.concat([ref_fresh.loc[:, common], ref_frozen.loc[:, common]])
    ref_target = ref_target.loc[ref_lin.index]
    y_ref = ref_target["state"].to_numpy()
    g_ref = ref_target["group"].to_numpy()
    y_val = val_target["state"].to_numpy()
    g_val = val_target["sampleid"].to_numpy()

    # Standard log1p(CP10K) matrices for mainstream scRNA-seq tools
    ref_cp10k = normalize_cp10k_log1p(ref_lin.to_numpy())
    val_harm_cp10k = normalize_cp10k_log1p(val_decoded.loc[:, common].to_numpy())
    # Naive user pipeline: treats mislabeled *_tpm.csv.gz as linear TPM and runs normalize_total(1e4) + log1p
    val_naive_cp10k = normalize_cp10k_log1p(val_raw_mislabeled.loc[:, common].to_numpy())

    # Also exact primary L2-LR matrices (CPM + log1p vs mixed-scale log1p(file))
    ref_cpm = normalize_shared(ref_lin, common)
    val_harm_cpm = normalize_shared(val_decoded, common)
    ref_mixed = np.log1p(ref_lin.to_numpy(dtype=np.float32))
    val_mixed = np.log1p(val_raw_mislabeled.loc[:, common].to_numpy(dtype=np.float32))

    hvg_idx = select_hvg_indices(ref_cp10k, n_top=2000)
    print(f"GSE184357 ref: {ref_cp10k.shape}, GSE227983 val: {val_harm_cp10k.shape}, HVGs: {len(hvg_idx)}", flush=True)

    # Evaluate each method on both unharmonized and harmonized inputs
    summary_rows = []
    confusion_rows = []
    pred_store: dict[tuple[str, str], pd.DataFrame] = {}

    def record(method: str, scale_mode: str, preds: np.ndarray):
        df = pd.DataFrame({"group": g_val, "true_state": y_val, "prediction": preds})
        stats, cm = summarize(df)
        summary_rows.append({"cohort": "GSE227983", "method": method, "scale_mode": scale_mode, **stats})
        for i, a in enumerate(CLASS):
            for j, b in enumerate(CLASS):
                confusion_rows.append(("GSE227983", method, scale_mode, a, b, int(cm[i, j])))
        pred_store[(method, scale_mode)] = df
        print(
            f"  {method:24s} | {scale_mode:14s} | F1={stats['patient_weighted_macro_f1']:.4f} "
            f"[{stats['macro_f1_lower']:.4f}, {stats['macro_f1_upper']:.4f}] | "
            f"AC={stats['recall_AC']:.3f} OC={stats['recall_OC']:.3f} OPC={stats['recall_OPC']:.3f}",
            flush=True,
        )

    # 1. Primary L2-LR (60-gene panel)
    lr_harm = lr_train(ref_cpm, y_ref, g_ref)
    record("Primary_L2_LR_60gene", "harmonized", lr_predict(lr_harm, val_harm_cpm))
    lr_mix = lr_train(ref_mixed, y_ref, g_ref)
    record("Primary_L2_LR_60gene", "unharmonized", lr_predict(lr_mix, val_mixed))
    # Also test Primary L2-LR under the naive CP10K+log1p-on-mislabeled-TPM scenario
    lr_cp10k = lr_train(ref_cp10k, y_ref, g_ref)
    record("Primary_L2_LR_CP10K", "harmonized", lr_predict(lr_cp10k, val_harm_cp10k))
    record("Primary_L2_LR_CP10K", "unharmonized", lr_predict(lr_cp10k, val_naive_cp10k))

    # 2. CellTypist (Science 2022) - train once on reference, evaluate both query scales
    ct_model_22 = train_celltypist_model(ref_cp10k, y_ref, common)
    record("CellTypist", "unharmonized", predict_celltypist(ct_model_22, val_naive_cp10k, common))
    record("CellTypist", "harmonized", predict_celltypist(ct_model_22, val_harm_cp10k, common))

    # 3. Scanpy ingest (PCA + kNN projection)
    record("Scanpy_ingest", "unharmonized", run_scanpy_ingest(ref_cp10k, y_ref, val_naive_cp10k, common, hvg_idx))
    record("Scanpy_ingest", "harmonized", run_scanpy_ingest(ref_cp10k, y_ref, val_harm_cp10k, common, hvg_idx))

    # 4. Harmony + cosine kNN
    record("Harmony_kNN", "unharmonized", run_harmony_knn(ref_cp10k, y_ref, g_ref, val_naive_cp10k, g_val, common, hvg_idx))
    record("Harmony_kNN", "harmonized", run_harmony_knn(ref_cp10k, y_ref, g_ref, val_harm_cp10k, g_val, common, hvg_idx))

    # 5. Spearman centroid (SingleR-style nonparametric control)
    record("Spearman_centroid_HVG", "unharmonized", run_spearman_centroid(ref_cp10k, y_ref, val_naive_cp10k, hvg_idx))
    record("Spearman_centroid_HVG", "harmonized", run_spearman_centroid(ref_cp10k, y_ref, val_harm_cp10k, hvg_idx))

    # Paired deltas (harmonized - unharmonized)
    delta_rows = []
    for method in ["Primary_L2_LR_60gene", "Primary_L2_LR_CP10K", "CellTypist", "Scanpy_ingest", "Harmony_kNN", "Spearman_centroid_HVG"]:
        d, lo, hi = paired_delta_ci(pred_store[(method, "harmonized")], pred_store[(method, "unharmonized")])
        delta_rows.append({"method": method, "delta_macro_f1": d, "delta_lower_95": lo, "delta_upper_95": hi})
        print(f"  Paired Delta ({method:24s}): {d:+.4f} (95% CI {lo:+.4f} to {hi:+.4f})", flush=True)

    return (
        pd.DataFrame(summary_rows),
        pd.DataFrame(confusion_rows, columns=["cohort", "method", "scale_mode", "true_state", "prediction", "cells"]),
        pd.DataFrame(delta_rows),
    )


def benchmark_gse210567() -> tuple[pd.DataFrame, pd.DataFrame]:
    print("\n=== [Part B] GSE210567 (Jessa 10x) Cross-Platform Benchmark ===", flush=True)
    meta_jessa = pd.read_csv(RESULTS / "jessa_inventory.tsv", sep="\t")
    selected = meta_jessa[meta_jessa.included].copy()
    assert len(selected) == 17

    # Build exact 14,553 shared gene universe
    ref_all = read_reference_metadata()
    ref_target = ref_all[ref_all["state"].ne("")].copy()
    val_all = read_validation_metadata()
    val_ids = val_all.index[val_all["state"].ne("")]
    import csv, gzip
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
    assert len(common) == 14640
    for accession in selected.accession:
        common = common.intersection(jessa_features(accession)[1], sort=False)
    assert len(common) == 14553, len(common)

    ref_lin = pd.concat([f.loc[:, common] for f in ref_frames])
    ref_meta = ref_target.loc[ref_lin.index]
    y_ref = ref_meta["state"].to_numpy()
    g_ref = ref_meta["group"].to_numpy()
    ref_cp10k = normalize_cp10k_log1p(ref_lin.to_numpy())
    hvg_idx = select_hvg_indices(ref_cp10k, n_top=2000)

    # Load all 17 10x samples (strictly mapped 3-state malignant cells: 41,927 cells)
    # Keep full 14,553-gene CP10K+log1p sparse matrix for CellTypist, and HVG dense slice for ingest/Harmony/Spearman
    q_sparse_blocks = []
    q_meta_blocks = []
    for row in selected.itertuples(index=False):
        gsm = row.accession
        feat_names, _ = jessa_features(gsm)
        barcodes = pd.read_csv(jessa_find(gsm, "barcodes.tsv"), sep="\t", header=None, dtype=str)[0]
        data = pd.read_csv(jessa_find(gsm, "metadata.NG2022.tsv"), sep="\t", keep_default_na=False).set_index("Cell_barcode")
        data = data.reindex(barcodes)
        feat_pos = pd.Series(feat_names.index[feat_names.isin(common)], index=feat_names[feat_names.isin(common)])
        mtx_file, = JESSA.glob(f"{gsm}_*_matrix.mtx.gz")
        mat = mmread(mtx_file).tocsr()
        sub = mat[feat_pos.loc[common].to_numpy(), :]  # (14553, n_barcodes)
        row_sums = np.asarray(sub.sum(axis=0)).ravel()
        strict_mask = (
            data[MALIGNANCY].eq("Malignant").to_numpy()
            & (row_sums > 0)
            & data[AUTHOR].isin(AUTHOR_STATES).to_numpy()
        )
        # Transpose to (n_cells, 14553) CSR float32 and apply CP10K + log1p in-place on sparse data
        cells_csr = sub[:, strict_mask].T.tocsr().astype(np.float32)
        scale_factors = (10_000.0 / row_sums[strict_mask]).astype(np.float32)
        row_nnz = np.diff(cells_csr.indptr)
        cells_csr.data *= np.repeat(scale_factors, row_nnz)
        np.log1p(cells_csr.data, out=cells_csr.data)
        q_sparse_blocks.append(cells_csr)
        sel = data.loc[strict_mask]
        q_meta_blocks.append(pd.DataFrame({
            "accession": gsm,
            "sample": row.sample,
            "group": row.group,
            "true_state": sel[AUTHOR].map(AUTHOR_STATES).to_numpy(),
        }))
        print(f"  Loaded {gsm} ({row.sample}): {cells_csr.shape[0]} strict cells", flush=True)

    q_sparse = sparse.vstack(q_sparse_blocks, format="csr")
    q_meta = pd.concat(q_meta_blocks, ignore_index=True)
    y_q = q_meta["true_state"].to_numpy()
    g_q = q_meta["group"].to_numpy()
    assert len(q_meta) == 41927, len(q_meta)
    print(f"Loaded GSE210567 strict matrix: {q_sparse.shape}", flush=True)

    summary_rows = []
    confusion_rows = []

    def record(method: str, preds: np.ndarray):
        df = pd.DataFrame({"group": g_q, "true_state": y_q, "prediction": preds})
        stats, cm = summarize(df)
        opc_total = int(cm[2].sum())
        opc_to_oc = int(cm[2, 1])
        opc_to_oc_pct = 100.0 * opc_to_oc / opc_total if opc_total else 0.0
        summary_rows.append({
            "cohort": "GSE210567",
            "method": method,
            "scale_mode": "harmonized_10x",
            **stats,
            "opc_to_oc_cells": opc_to_oc,
            "opc_to_oc_pct": round(opc_to_oc_pct, 2),
        })
        for i, a in enumerate(CLASS):
            for j, b in enumerate(CLASS):
                confusion_rows.append(("GSE210567", method, "harmonized_10x", a, b, int(cm[i, j])))
        print(
            f"  {method:24s} | F1={stats['patient_weighted_macro_f1']:.4f} "
            f"[{stats['macro_f1_lower']:.4f}, {stats['macro_f1_upper']:.4f}] | "
            f"AC={stats['recall_AC']:.3f} OC={stats['recall_OC']:.3f} OPC={stats['recall_OPC']:.3f} | "
            f"OPC->OC={opc_to_oc}/{opc_total} ({opc_to_oc_pct:.1f}%)",
            flush=True,
        )

    # 1. CellTypist on sparse 10x matrix (deterministic seed)
    np.random.seed(RNG_SEED)
    ad_ref = make_adata(ref_cp10k, pd.DataFrame({"state": y_ref}), common)
    ad_qry_sparse = ad.AnnData(X=q_sparse, obs=pd.DataFrame(index=[f"j{i}" for i in range(len(q_meta))]))
    ad_qry_sparse.var_names = pd.Index(common.astype(str))
    ct_model = celltypist.train(
        ad_ref, labels="state", n_jobs=2, feature_selection=True, use_SGD=False, check_expression=True, random_state=RNG_SEED
    )
    ct_pred = celltypist.annotate(ad_qry_sparse, model=ct_model, majority_voting=False).predicted_labels["predicted_labels"].to_numpy(dtype=str)
    record("CellTypist", ct_pred)
    del ad_qry_sparse

    # Extract dense HVG matrix for Scanpy ingest, Harmony-kNN, and Spearman-centroid
    q_hvg = q_sparse[:, hvg_idx].toarray().astype(np.float32)
    ref_hvg = ref_cp10k[:, hvg_idx]
    hvg_genes = common[hvg_idx]
    local_idx = np.arange(len(hvg_idx))

    # 2. Scanpy ingest
    record("Scanpy_ingest", run_scanpy_ingest(ref_hvg, y_ref, q_hvg, hvg_genes, local_idx))

    # 3. Harmony-kNN
    record("Harmony_kNN", run_harmony_knn(ref_hvg, y_ref, g_ref, q_hvg, g_q, hvg_genes, local_idx))

    # 4. Spearman centroid (SingleR-style)
    record("Spearman_centroid_HVG", run_spearman_centroid(ref_hvg, y_ref, q_hvg, local_idx))

    return (
        pd.DataFrame(summary_rows),
        pd.DataFrame(confusion_rows, columns=["cohort", "method", "scale_mode", "true_state", "prediction", "cells"]),
    )


def main():
    t0 = perf_counter()
    s22, c22, d22 = benchmark_gse227983()
    s21, c21 = benchmark_gse210567()

    s22.to_csv(RESULTS / "benchmark_gse227983_metrics.tsv", sep="\t", index=False)
    d22.to_csv(RESULTS / "benchmark_gse227983_paired_deltas.tsv", sep="\t", index=False)
    s21.to_csv(RESULTS / "benchmark_gse210567_metrics.tsv", sep="\t", index=False)
    pd.concat([c22, c21], ignore_index=True).to_csv(RESULTS / "benchmark_confusion_matrices.tsv", sep="\t", index=False)
    print(f"\nBenchmark completed in {perf_counter() - t0:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
