"""Patient-grouped transfer and the quantitative reused-cell audit."""
from collections import Counter
import gzip
from pathlib import Path
import re
import resource
import sys
from time import perf_counter

import numpy as np
import pandas as pd
from scipy.stats import pearsonr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import confusion_matrix
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.preprocessing import StandardScaler

from inputs import DATA, RESULTS, TARGET_STATES, gene_matrix, normalize_shared, read_reference_metadata, read_validation_metadata

RNG_SEED = 207
MARKERS_PER_CLASS = 20
MIN_WITHIN_GROUP = 5
CLASS = np.array(TARGET_STATES)
ALIAS = {"BCH836": "BT836", "BCH869": "BT869", "BCH1126": "BT1126"}

def diagnostic_key(cell):
    match = re.fullmatch(r"([A-Za-z\d]+)[._-]?P0*(\d+)[._-]?([A-H]\d{2})", cell, re.I)
    if not match:
        return None
    sample, plate, well = match.groups()
    return ALIAS.get(sample, sample), int(plate), well.upper()

def matrix_sets(harmonize=True):
    ref = read_reference_metadata()
    val = read_validation_metadata()
    ref_target = ref[ref["state"].ne("")].copy()
    val_target = val[val["state"].ne("")].copy()
    fresh = ref_target[ref_target["preparation"].eq("fresh")]
    frozen = ref_target[ref_target["preparation"].eq("frozen")]
    fold_matrices = [
        gene_matrix("GSE184357_counts_fresh_postFilter.txt.gz", fresh.index),
        gene_matrix("GSE184357_counts_frozen_postFilter.txt.gz", frozen.index),
        gene_matrix("GSE227983_tumor_ss2_tpm.csv.gz", val_target.index, sep=",", scale="log1p" if harmonize else "linear")
    ]
    common = fold_matrices[0].columns
    for frame in fold_matrices[1:]:
        common = common.intersection(frame.columns, sort=False)
    assert {"PDGFRA", "SOX10", "SOX9", "TFEB"}.issubset(common)
    merged = pd.concat([frame.loc[:, common] for frame in fold_matrices[:2]])
    ref_target = ref_target.loc[merged.index]
    if harmonize:
        ref_x = normalize_shared(merged, common)
        alt_x = normalize_shared(fold_matrices[2], common)
    else:
        # Specifically reproduce the mis-scaled input treatment as a diagnostic control.
        ref_x = np.log1p(merged.to_numpy())
        alt_x = np.log1p(fold_matrices[2].loc[:, common].to_numpy())
    return ref, val, ref_target, val_target, common, ref_x, alt_x

def marker_selection(x, y, groups, n_markers=MARKERS_PER_CLASS):
    """Rank within-group state contrasts, giving each patient group equal influence."""
    candidates = []
    contrasts = {}
    for state in CLASS:
        grouped = []
        for group in np.unique(groups):
            group_selected = groups == group
            pos = group_selected & (y == state)
            neg = group_selected & (y != state)
            if pos.sum() >= MIN_WITHIN_GROUP and neg.sum() >= MIN_WITHIN_GROUP:
                grouped.append(x[pos].mean(axis=0) - x[neg].mean(axis=0))
        assert len(grouped) >= 2, (state, len(grouped))
        paired = np.stack(grouped)
        mean = paired.mean(axis=0)
        consistency = (paired > 0).mean(axis=0)
        score = mean * consistency
        order = np.argsort(-score, kind="stable")
        top = order[:n_markers]
        assert (score[top] > 0).all()
        contrasts[state] = [(int(col), float(mean[col]), float(consistency[col]), len(grouped))
                            for col in top]
        candidates.extend(top)
    return np.array(list(dict.fromkeys(candidates))), contrasts

def train(x, y, groups, n_markers=MARKERS_PER_CLASS):
    columns, markers = marker_selection(x, y, groups, n_markers)
    scale, model = fit_columns(x[:, columns], y, groups)
    return columns, markers, scale, model

def fit_columns(x, y, groups):
    scale = StandardScaler().fit(x)
    # Balance tumour representation and class representation within a tumour.
    combination = Counter(zip(groups, y))
    per_group = Counter(g for g, _ in combination)
    weights = np.array([1 / (per_group[g] * combination[g, s]) for g, s in zip(groups, y)])
    weights *= len(weights) / weights.sum()
    model = LogisticRegression(max_iter=500, C=1.0, random_state=RNG_SEED)
    model.fit(scale.transform(x), y, sample_weight=weights)
    return scale, model

def predict(fitted, x):
    columns, _, scale, model = fitted
    return model.predict(scale.transform(x[:, columns]))

def cf_score(matrix):
    correct = np.diag(matrix)
    denominator = matrix.sum(0) + matrix.sum(1)
    macro_f1 = np.divide(2 * correct, denominator, out=np.zeros(3),
                         where=denominator > 0).mean()
    recall = np.divide(correct, matrix.sum(1), out=np.zeros(3), where=matrix.sum(1) > 0)
    return float(macro_f1), float(recall.mean()), recall

def summarize(frame, with_ci=True):
    groups = []
    possible = set(frame["true_state"])
    assert possible == set(CLASS), possible
    for _, interval in frame.groupby("group", sort=True):
        tab = confusion_matrix(interval["true_state"], interval["prediction"], labels=CLASS)
        groups.append(tab / tab.sum())
    matrices = np.stack(groups)
    f1, balanced, recall = cf_score(matrices.sum(0))
    pooled = confusion_matrix(frame["true_state"], frame["prediction"], labels=CLASS)
    record = {
        "groups": len(groups), "cells": len(frame), "patient_weighted_macro_f1": f1,
        "patient_weighted_balanced_accuracy": balanced, "cell_pooled_macro_f1": cf_score(pooled)[0],
        **{f"recall_{state}": float(recall[i]) for i, state in enumerate(CLASS)},
        **{f"support_{state}": int(pooled[i].sum()) for i, state in enumerate(CLASS)},
    }
    if with_ci:
        rng = np.random.default_rng(RNG_SEED)
        samples = []
        trials = 2000
        for draw in rng.integers(0, len(groups), size=(trials, len(groups))):
            m = matrices[draw].sum(0)
            if all(m.sum(1) > 0):
                samples.append(cf_score(m)[0])
        record["bootstrap_valid"] = len(samples)
        record["macro_f1_lower"] = float(np.quantile(samples, .025))
        record["macro_f1_upper"] = float(np.quantile(samples, .975))
    return record, pooled

def evaluate(name, y, predicted, groups, meta, summary, predictions, matrices):
    detail = pd.DataFrame(dict(evaluation=name, cell=meta.index, group=groups,
                               true_state=y, prediction=predicted))
    record, pooled = summarize(detail)
    predictions.append(detail)
    summary.append({"evaluation": name, **record})
    for i, a in enumerate(CLASS):
        for j, b in enumerate(CLASS):
            matrices.append((name, a, b, pooled[i, j]))
    print(name, record["groups"], record["cells"], round(record["patient_weighted_macro_f1"], 4), flush=True)
    return detail

def overlap_pairs(metadata):
    earlier = {}
    prior_path = DATA / "GSE102130_family.soft.gz"
    with gzip.open(prior_path, "rt") as f:
        for row in f:
            if row.startswith("!Sample_title = "):
                title = row.split(" = ",1)[1].strip()
            elif row.strip() == "!Sample_characteristics_ch1 = sample type: human tumor":
                standardized = diagnostic_key(title)
                if standardized:
                    assert standardized not in earlier
                    earlier[standardized] = title
    coincident = [(cell, earlier[diagnostic_key(cell)]) for cell in metadata.index
                  if diagnostic_key(cell) in earlier]
    matched = pd.DataFrame(coincident, columns=["reference_cell", "earlier_cell"]).set_index("reference_cell")
    overlap = metadata.join(matched, how="inner")
    assert len(overlap) == 2449 and overlap["sample"].nunique() == 6
    return overlap

def write_composition(ref_all, val_all):
    # Keep all submitted annotations separate from the three-state analysis population.
    ref_all.groupby(["sample", "group", "age", "location", "preparation", "annotation"], dropna=False).size().rename(
        "cell_records").reset_index().to_csv(RESULTS / "reference_sample_annotations.tsv", sep="\t", index=False)
    val_all.groupby(["sampleid", "Age", "RadioChemoTreatBeforeSurgery", "CellAnnot"], dropna=False).size().rename(
        "cell_records").reset_index().to_csv(RESULTS / "transfer_sample_annotations.tsv", sep="\t", index=False)
    res = []
    for cohort, metadata, group_col, sample_col in (
        ("GSE184357", ref_all, "group", "sample"),
        ("GSE227983", val_all, "sampleid", "sampleid"),
    ):
        for sample, a in metadata.groupby(sample_col):
            eligible = a[a["state"].ne("")]
            counts = Counter(eligible["state"])
            res.append(dict(cohort=cohort, sample=sample, group=a[group_col].iloc[0],
                            three_state_cells=len(eligible), source_records=len(a),
                            **{state: counts[state] for state in CLASS}))
    pd.DataFrame(res).to_csv(RESULTS / "sample_composition.tsv", sep="\t", index=False)

def main():
    start = perf_counter()
    RESULTS.mkdir(exist_ok=True)
    ref_all, val_all, ref, val, genes, x, external = matrix_sets()
    print("Matrix dimensions", x.shape, external.shape, flush=True)
    y = ref["state"].to_numpy()
    group = ref["group"].to_numpy()
    yval = val["state"].to_numpy()
    gval = val["sampleid"].to_numpy()
    summary, predictions, matrices = [], [], []
    folds_out = []
    splitters = {
        "random_cells": StratifiedKFold(n_splits=5, shuffle=True, random_state=RNG_SEED),
        "held_out_groups": GroupKFold(n_splits=5, **({"shuffle": True, "random_state": RNG_SEED} if "shuffle" in __import__("inspect").signature(GroupKFold.__init__).parameters else {}))
    }
    for name, splitter in splitters.items():
        labels = np.empty(len(y), dtype="U3")
        for fold, (i, j) in enumerate(splitter.split(x, y, group if name == "held_out_groups" else None), start=1):
            if name == "held_out_groups":
                assert not set(group[i]) & set(group[j])
            folds_out.append([name, fold, len(i), len(j), len(set(group[i])), len(set(group[j])),
                              len(set(group[i]) & set(group[j]))])
            labels[j] = predict(train(x[i], y[i], group[i]), x[j])
        evaluate(name, y, labels, group, ref, summary, predictions, matrices)
    pd.DataFrame(folds_out, columns=["split","fold","train_cells","test_cells","train_groups","test_groups","shared_groups"]).to_csv(
        RESULTS / "folds.tsv", sep="\t", index=False)
    for train_mode, test_mode in [("fresh", "frozen"), ("frozen", "fresh")]:
        a = ref["preparation"].eq(train_mode).to_numpy()
        b = ref["preparation"].eq(test_mode).to_numpy()
        assert not set(group[a]) & set(group[b])
        evaluate(f"{train_mode}_to_{test_mode}", y[b], predict(train(x[a], y[a], group[a]), x[b]),
                 group[b], ref.loc[b], summary, predictions, matrices)

    full = train(x, y, group)
    external_prediction = predict(full, external)
    candidates = [
        ("cross_study_all", np.ones(len(val), dtype=bool)),
        ("cross_study_at_least_20", val["sampleid"].map(val["sampleid"].value_counts()).ge(20).to_numpy()),
        ("cross_study_no_prior_radiochemo", val["RadioChemoTreatBeforeSurgery"].eq("No").to_numpy()),
        ("cross_study_no_prior_radiochemo_at_least_20", (
            val["RadioChemoTreatBeforeSurgery"].eq("No") &
            val["sampleid"].map(val["sampleid"].value_counts()).ge(20)
        ).to_numpy()),
    ]
    for name, selected in candidates:
        evaluate(name, yval[selected], external_prediction[selected], gval[selected], val.loc[selected],
                 summary, predictions, matrices)
    for marker_n in (10, 40):
        fitted = train(x, y, group, marker_n)
        evaluate(f"cross_study_{marker_n}_markers_per_state", yval, predict(fitted, external), gval, val,
                 summary, predictions, matrices)

    # No shared identifiers is a check of the public ID strings, not proof of donor independence.
    print("Cross-study ID string intersections", len(set(ref_all.index) & set(val_all.index)),
          len(set(ref_all["sample"]) & set(val_all["sampleid"])), flush=True)
    marker_records = [{"state": state, "rank": i, "gene": genes[column], "mean_paired_log_difference": diff,
                       "fraction_groups_positive": match, "within_group_contrast_n": n}
                      for state, panel in full[1].items() for i, (column, diff, match, n) in enumerate(panel, 1)]
    pd.DataFrame(marker_records).to_csv(RESULTS / "reference_markers.tsv", sep="\t", index=False)

    # Real reused cells across accessions. Evaluation labels are inherited from
    # GSE184357 to isolate the effect of sample reuse; they are not independent truth.
    shared_all = overlap_pairs(ref_all)
    shared = shared_all.loc[shared_all.index.intersection(ref.index, sort=False)]
    old = gene_matrix("GSE102130_K27Mproject.RSEM.vh20170621.txt.gz", shared_all["earlier_cell"])
    overlap_records = []
    for sample, pair in shared_all.groupby("sample", sort=False):
        overlap_records.append(dict(reference_sample=sample,
            earlier_sample=re.split(r"[._-]P", pair["earlier_cell"].iloc[0], 1)[0],
            location=pair["location"].iloc[0], shared_cells=len(pair),
            three_state_cells=int(pair["state"].ne("").sum())))
    pd.DataFrame(overlap_records).to_csv(RESULTS / "overlap.tsv", sep="\t", index=False)
    old_features = genes.intersection(old.columns, sort=False)
    # Refit both allocations on exactly the same gene universe.
    mapped_cols = genes.get_indexer(old_features)
    xa = x[:, mapped_cols]
    assert old_features.equals(genes)  # Both releases have the full analysis gene intersection.
    o = normalize_shared(old.loc[shared["earlier_cell"]], old_features)
    lockout = np.isin(group, shared["group"].unique())
    assert lockout.any() and (~lockout).any()
    for label, train_select in (
        ("reused_cells_training_includes_same_donors", np.ones(len(group), dtype=bool)),
        ("reused_cells_training_excludes_all_six_donors", ~lockout),
    ):
        fitted = train(xa[train_select], y[train_select], group[train_select])
        evaluate(label, shared["state"].to_numpy(), predict(fitted, o), shared["group"].to_numpy(),
                 shared, summary, predictions, matrices)
    group_excluded = np.empty(len(shared), dtype="U3")
    for one_group in shared["group"].unique():
        mask_train = group != one_group
        mask_test = shared["group"].eq(one_group).to_numpy()
        group_excluded[mask_test] = predict(train(xa[mask_train], y[mask_train], group[mask_train]),
                                            o[mask_test])
    evaluate("reused_cells_training_excludes_each_test_donor", shared["state"].to_numpy(), group_excluded,
             shared["group"].to_numpy(), shared, summary, predictions, matrices)
    # Paired numerical comparison on 512 variable genes chosen by reference variance.
    var = xa.var(0)
    pick = np.argsort(var, kind="stable")[-512:]
    paired_rows = ref.index.get_indexer(shared.index)
    first = xa[paired_rows][:, pick]
    earlier = o[:, pick]
    amp = pearsonr(first, earlier, axis=1).statistic
    pd.DataFrame(dict(sample=shared["sample"].to_numpy(), pearson_r=amp)).groupby("sample").agg(
        reprofiled_cells=("pearson_r","size"), median_pearson=("pearson_r","median"),
        min_pearson=("pearson_r","min")
    ).reset_index().to_csv(RESULTS / "reused_expression_agreement.tsv", sep="\t", index=False)

    # Descriptive prediction for the two spinal tumours from models trained without them.
    spinal = ref["location"].eq("spinal").to_numpy()
    assert set(ref.loc[spinal,"sample"]) == {"BT1462", "pSCG1"}
    evaluate("spinal_two_samples_descriptive", y[spinal], predict(train(x[~spinal], y[~spinal], group[~spinal]), x[spinal]),
             group[spinal], ref.loc[spinal], summary, predictions, matrices)
    write_composition(ref_all, val_all)
    pd.DataFrame(summary).to_csv(RESULTS / "validation_metrics.tsv", sep="\t", index=False)
    pd.DataFrame(matrices, columns=["evaluation","true_state","prediction","cells"]).to_csv(
        RESULTS / "confusion_matrices.tsv", sep="\t", index=False)
    all_pred = pd.concat(predictions)
    all_pred.groupby(["evaluation","group","true_state","prediction"]).size().rename(
        "cells").reset_index().to_csv(RESULTS / "group_predictions.tsv", sep="\t", index=False)
    run = {"reference_records": len(ref_all), "reference_sample_codes": ref_all["sample"].nunique(),
           "reference_conservative_groups": ref_all["group"].nunique(), "transfer_records": len(val_all),
           "transfer_codes": val_all["sampleid"].nunique(), "common_genes": len(genes), "old_common_genes": len(old_features),
           "n_reused_all": len(shared_all), "n_reused_three_state": len(shared),
           "elapsed_seconds": round(perf_counter()-start, 2),
           "rss_MiB": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/(1024**2 if sys.platform=="darwin" else 1024),2)}
    pd.Series(run, name="value").to_csv(RESULTS / "state_run.tsv", sep="\t")
    print(run, flush=True)

if __name__ == "__main__":
    main()
