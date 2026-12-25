"""Cross-study diagnostics, exploratory transformations and matched reference."""
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

from inputs import RESULTS, TARGET_STATES
from state_analysis import matrix_sets, train, predict, summarize

def relative_ranks(values):
    return rankdata(values, method="average", axis=1) / values.shape[1]

def matrix_standardize(values):
    return (values - values.mean(axis=0)) / np.maximum(values.std(axis=0), 1e-5)

def within_group_center(values, groups):
    out = values.copy()
    for group in np.unique(groups):
        i = groups == group
        out[i] -= out[i].mean(axis=0)
    return out

def main():
    _, _, ref, val, genes, x, external = matrix_sets()
    y = ref["state"].to_numpy()
    yval = val["state"].to_numpy()
    groups = ref["group"].to_numpy()
    gval = val["sampleid"].to_numpy()
    states = np.array(TARGET_STATES)
    fit = train(x, y, groups)
    chosen, markers, _, _ = fit
    xr, xv = x[:,chosen], external[:,chosen]
    rows = []
    summaries = []

    def add(name, predictions):
        d = pd.DataFrame(dict(group=gval, true_state=yval, prediction=predictions))
        g = d.groupby(["group","true_state","prediction"]).size().rename("cells").reset_index()
        g["evaluation"] = name
        summaries.append(g)
        score = summarize(d)[0]
        rows.append({"evaluation":name, **score})
        print(name, score["patient_weighted_macro_f1"], score["recall_AC"], flush=True)
    add("primary_scale_corrected",predict(fit,external))
    _, _, _, _, uncorrected_genes, uncorrected_reference, uncorrected_test = matrix_sets(harmonize=False)
    assert genes.equals(uncorrected_genes)
    add("negative_control_file_scales_mixed",predict(train(uncorrected_reference,y,groups),uncorrected_test))
    del uncorrected_reference, uncorrected_test
    match = (ref["age"].eq("pediatric") & ref["preparation"].eq("fresh") & ref["location"].ne("spinal")).to_numpy()
    age_fit = train(x[match], y[match], groups[match])
    add("only_fresh_pediatric_intracranial_training", predict(age_fit,external))
    model = LogisticRegression(C=1.0,max_iter=500)
    transforms = (
        ("within_cell_rank", relative_ranks(xr), relative_ranks(xv)),
        ("unlabelled_cohort_gene_standardization", matrix_standardize(xr), matrix_standardize(xv)),
        ("unlabelled_within_sample_centering", within_group_center(xr,groups), within_group_center(xv,gval)),
    )
    for name, z, zv in transforms:
        # Reuse the same tumour/class weighting rule across transformations.
        keys, combinations = np.unique(np.column_stack([groups, y]).astype(str), axis=0, return_counts=True)
        counts = dict(zip(map(tuple,keys),combinations))
        group_ids, group_counts = np.unique(keys[:,0], return_counts=True)
        group_states = dict(zip(group_ids,group_counts))
        w = np.array([1/(counts[(g,s)]*group_states[g]) for g,s in zip(groups,y)])
        w *= len(w)/w.sum()
        model.fit(z, y, sample_weight=w)
        add(name,model.predict(zv))
    va_ranks = relative_ranks(xv)
    marker_lookup = {k:j for j,k in enumerate(chosen)}
    panel_columns = {state: np.array([marker_lookup[c] for c, *_ in markers[state]]) for state in states}
    mean_ranks = np.column_stack([va_ranks[:,panel_columns[state]].mean(axis=1) for state in states])
    add("within_cell_marker_rank_argmax",states[np.argmax(mean_ranks, axis=1)])
    pd.DataFrame(rows).to_csv(RESULTS/"cross_study_sensitivity.tsv",sep="\t",index=False)
    pd.concat(summaries).to_csv(RESULTS/"sensitivity_group_predictions.tsv",sep="\t",index=False)

    sample_auc = []
    diagnostic = []
    for i,state in enumerate(states):
        score = mean_ranks[:,i]
        for group in np.unique(gval):
            keep = gval==group
            binary = yval[keep]==state
            if binary.sum() < 5 or (~binary).sum() < 5:
                continue
            sample_auc.append(dict(sample=group, state=state, positives=int(binary.sum()), negatives=int((~binary).sum()),
                                   roc_auc=roc_auc_score(binary,score[keep])))
        binary = yval==state
        panel = panel_columns[state]
        reference_state_means = xr[y==state][:,panel].mean()
        validation_state_means = xv[binary][:,panel].mean()
        other_val = xv[~binary][:,panel].mean()
        diagnostic.append(dict(state=state,cell_pooled_auc=roc_auc_score(binary,score),
                               reference_labelled_cells=int((y==state).sum()),validation_labelled_cells=int(binary.sum()),
                               mean_reference_log_tpm_panel=float(reference_state_means),
                               mean_validation_log_tpm_panel_in_state=float(validation_state_means),
                               mean_validation_log_tpm_panel_outside_state=float(other_val)))
    pd.DataFrame(sample_auc).to_csv(RESULTS/"external_within_sample_scores.tsv",sep="\t",index=False)
    pd.DataFrame(diagnostic).to_csv(RESULTS/"external_panel_diagnostics.tsv",sep="\t",index=False)
    print(pd.DataFrame(diagnostic).to_string(index=False),flush=True)

if __name__ == "__main__":
    main()
